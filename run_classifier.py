import argparse
import os
import struct
import subprocess
import tempfile
import timeit

import numpy as np
import xgboost as xgb

from training_manifest import load_training_set_sha256

HP_DOSAGE_FEATURES = ["HP_HOM_POSTERIOR", "HP_HOM_LOGLIK_DIFF", "HP_EFFECTIVE_DEPTH"]


def read_feature_names(model_dir, stage, model):
    path = os.path.join(model_dir, stage, model + ".features")
    with open(path) as f:
        names = f.read().splitlines()
    if not names or len(set(names)) != len(names) or any(not name for name in names):
        raise RuntimeError(f"Invalid feature list in {path}.")
    return names


def validate_genotype_features(model_dir):
    # Extract the GT schema once. Every other stage uses the same ordered base columns.
    for filename in os.listdir(os.path.join(model_dir, "yes_or_no")):
        if not filename.endswith(".ubj"):
            continue
        model = os.path.splitext(filename)[0]
        base = read_feature_names(model_dir, "yes_or_no", model)
        extra = HP_DOSAGE_FEATURES if model == "HP" else []
        if set(base).intersection(HP_DOSAGE_FEATURES) or read_feature_names(model_dir, "gts", model) != base + extra:
            raise RuntimeError(f"Unexpected genotype feature schema for {model}. Retrain the model.")
        for stage in ("eref", "exact"):
            if os.path.isfile(os.path.join(model_dir, stage, filename)) and read_feature_names(model_dir, stage, model) != base:
                raise RuntimeError(f"Unexpected {stage} feature schema for {model}.")


# models of the DUP records (INS_TO_DUP excluded) covered by the copy number model
CNU_MODELS = ("DUP", "DUP_LARGE", "DUP_LARGE_NOEXL")

# DUPs with a copy number model probability at least this high are reported as having an unresolved copy number; chosen on the
# HGSVC3 training samples (chromosome-held-out) as the highest value keeping >= 90% of untagged DUPs correctly sized in both call
# and catalogue-genotyping mode (0.245, rounded to 0.25)
# This threshold was selected for the pooled 0.12.3 model.
CNU_THRESHOLD = 0.25

# One record of the prediction bundle read by write_classifier_vcf.
PREDICTION_DTYPE = np.dtype([("record_idx", "<u8"), ("gt", "i1"), ("force_missing_ref", "i1"), ("epr", "<f4"), ("hopr", "<f4"), ("expr", "<f4"), ("erefa", "i1"), ("cnu", "i1")])


class Classifier:
    def get_extractor_path():
        surveyor_path = os.path.dirname(os.path.realpath(__file__))
        extractor_path = os.path.join(surveyor_path, "bin", "extract_features")
        if os.path.isfile(extractor_path):
            return extractor_path
        build_extractor_path = os.path.join(surveyor_path, "build", "bin", "extract_features")
        if os.path.isfile(build_extractor_path):
            return build_extractor_path
        raise RuntimeError("extract_features was not found. Build SurVeyor before running run_classifier.py.")

    def get_default_feature_names():
        result = subprocess.run([Classifier.get_extractor_path(), "--list-features"], check=True, capture_output=True, text=True)
        feature_names = result.stdout.splitlines()
        if not feature_names:
            raise RuntimeError("extract_features returned an empty default feature schema.")
        if len(feature_names) != len(set(feature_names)):
            raise RuntimeError("extract_features returned duplicate default feature names.")
        return feature_names

    def get_writer_path():
        surveyor_path = os.path.dirname(os.path.realpath(__file__))
        writer_path = os.path.join(surveyor_path, "bin", "write_classifier_vcf")
        if os.path.isfile(writer_path):
            return writer_path
        build_writer_path = os.path.join(surveyor_path, "build", "bin", "write_classifier_vcf")
        if os.path.isfile(build_writer_path):
            return build_writer_path
        raise RuntimeError("write_classifier_vcf was not found. Build SurVeyor before running run_classifier.py.")

    def read_array(feature_bundle, dtype, shape):
        values = np.empty(shape, dtype=dtype)
        if values.size > 0 and feature_bundle.readinto(memoryview(values).cast("B")) != values.nbytes:
            raise RuntimeError("Truncated C++ feature bundle.")
        return values

    # Returns the features and the VCF record indexes of the variants of each model.
    def load_feature_bundle(feature_bundle):
        data, record_idxs = dict(), dict()
        if feature_bundle.read(8) != b"SVFEAT3\0":
            raise RuntimeError("Invalid C++ feature bundle.")
        n_models = struct.unpack("<I", feature_bundle.read(4))[0]
        for _ in range(n_models):
            model_name_len = struct.unpack("<I", feature_bundle.read(4))[0]
            model_name = feature_bundle.read(model_name_len).decode("utf-8")
            n_variants = struct.unpack("<Q", feature_bundle.read(8))[0]
            n_features = struct.unpack("<I", feature_bundle.read(4))[0]
            if n_variants > 0:
                record_idxs[model_name] = Classifier.read_array(feature_bundle, "<u8", n_variants)
                data[model_name] = Classifier.read_array(feature_bundle, "<f8", (n_variants, n_features))
        return data, record_idxs

    def extract_features(vcf_fname, stats_fname, feature_dir, threads):
        # Read the features through a pipe, because writing them to disk can take longer than computing them.
        command = [Classifier.get_extractor_path(), vcf_fname, stats_fname, feature_dir, "/dev/stdout", str(threads)]
        with subprocess.Popen(command, stdout=subprocess.PIPE, bufsize=1<<20) as extractor:
            try:
                data, record_idxs = Classifier.load_feature_bundle(extractor.stdout)
            except Exception:
                extractor.stdout.close()
                if extractor.wait() != 0:
                    raise subprocess.CalledProcessError(extractor.returncode, command)
                raise
        if extractor.returncode != 0:
            raise subprocess.CalledProcessError(extractor.returncode, command)
        return data, record_idxs

    def write_prediction_bundle(predictions_fname, predictions):
        with open(predictions_fname, "wb") as predictions_file:
            predictions_file.write(b"SVPRED3\0")
            predictions_file.write(struct.pack("<Q", len(predictions)))
            predictions_file.write(predictions.tobytes())

    @staticmethod
    def predict_with_proba(classifier, data):
        if classifier.objective == "binary:logistic" and classifier.n_classes_ == 2:
            probas = classifier.predict_proba(data)
            predictions = np.zeros(probas.shape[0], dtype=int)
            predictions[probas[:, 1] > 0.5] = 1
            return (predictions, probas)
        return (classifier.predict(data), classifier.predict_proba(data))

    def run_classifier(in_vcf, out_vcf, stats_fname, model_dir, threads=1):
        cmd = "Classifier.run_classifier %s %s %s %s --threads %d" % (in_vcf, out_vcf, stats_fname, model_dir, threads)
        print("Executing:", cmd)
        training_set_sha256 = load_training_set_sha256(model_dir)
        if training_set_sha256 is None:
            print("Warning: model directory has no training_manifest.json; the output VCF will not identify its training set.")

        parse_start_time = timeit.default_timer()
        validate_genotype_features(model_dir)
        test_data, test_record_idxs = Classifier.extract_features(in_vcf, stats_fname, os.path.join(model_dir, "gts"), threads)
        print("Feature parsing was run in %.2f seconds" % (timeit.default_timer()-parse_start_time))

        classification_start_time = timeit.default_timer()
        model_calls = [np.empty(0, dtype=PREDICTION_DTYPE)]
        for model_name, gt_data in test_data.items():
            base_data = gt_data[:, :-len(HP_DOSAGE_FEATURES)] if model_name == "HP" else gt_data
            calls = np.zeros(len(gt_data), dtype=PREDICTION_DTYPE)
            calls["record_idx"] = test_record_idxs[model_name]
            calls["hopr"] = calls["expr"] = np.nan
            calls["erefa"] = calls["cnu"] = -1
            model_calls.append(calls)

            model_file = os.path.join(model_dir, "yes_or_no", model_name+'.ubj')
            classifier = xgb.XGBClassifier(n_jobs=threads)
            classifier.load_model(model_file)
            predictions, eprs = Classifier.predict_with_proba(classifier, base_data)
            calls["gt"] = predictions
            calls["epr"] = eprs[:, 1]

            if model_name in CNU_MODELS:
                model_file = os.path.join(model_dir, "cnu", model_name+'.ubj')
                if not os.path.isfile(model_file):
                    raise RuntimeError(f"Copy number model not found: {model_file}. This model directory was trained without a copy number model; you must retrain it.")
                cnu_features_file = os.path.join(model_dir, "cnu", model_name+'.features')
                yes_or_no_features_file = os.path.join(model_dir, "yes_or_no", model_name+'.features')
                for features_file in (cnu_features_file, yes_or_no_features_file):
                    if not os.path.isfile(features_file):
                        raise RuntimeError(f"Copy number feature schema not found: {features_file}.")
                with open(cnu_features_file) as cnu_features, open(yes_or_no_features_file) as yes_or_no_features:
                    if cnu_features.read().splitlines() != yes_or_no_features.read().splitlines():
                        raise RuntimeError(f"Copy number feature schema mismatch: {cnu_features_file} must match {yes_or_no_features_file} in order.")
                classifier.load_model(model_file)
                calls["cnu"] = classifier.predict_proba(base_data)[:, 1] >= CNU_THRESHOLD

            positives = np.flatnonzero(predictions == 1)
            if len(positives) == 0:
                continue
            positive_data = base_data[positives]
            classifier.load_model(os.path.join(model_dir, "gts", model_name+'.ubj'))
            predictions, hoprs = Classifier.predict_with_proba(classifier, gt_data[positives])
            calls["gt"][positives] = np.where(predictions == 1, 2, 1)
            calls["hopr"][positives] = hoprs[:, 1]
            calls["force_missing_ref"][positives] = model_name in ("DUP_LARGE", "DUP_LARGE_NOEXL", "INS_TO_DUP_LARGE")

            het_mask = predictions != 1
            if het_mask.any():
                calls["erefa"][positives[het_mask]] = 0
                model_file = os.path.join(model_dir, "eref", model_name+".ubj")
                if os.path.exists(model_file):
                    classifier.load_model(model_file)
                    calls["erefa"][positives[het_mask]] = classifier.predict(positive_data[het_mask])

            model_file = os.path.join(model_dir, "exact", model_name+".ubj")
            if os.path.exists(model_file):
                classifier.load_model(model_file)
                calls["expr"][positives] = classifier.predict_proba(positive_data)[:, 1]
        print("Classification was run in %.2f seconds" % (timeit.default_timer()-classification_start_time))

        write_start_time = timeit.default_timer()
        output_dir = os.path.dirname(os.path.abspath(out_vcf))
        with tempfile.TemporaryDirectory(prefix=".surveyor-predictions-", dir=output_dir) as temp_dir:
            predictions_fname = os.path.join(temp_dir, "predictions.bin")
            Classifier.write_prediction_bundle(predictions_fname, np.concatenate(model_calls))
            subprocess.run([Classifier.get_writer_path(), in_vcf, predictions_fname, out_vcf, training_set_sha256 if training_set_sha256 is not None else ".", str(threads)], check=True)
        print("VCF writing was run in %.2f seconds" % (timeit.default_timer()-write_start_time))


if __name__ == "__main__":
    cmd_parser = argparse.ArgumentParser(description='Classify SVs using C++ feature extraction and the existing XGBoost models.')
    cmd_parser.add_argument('in_vcf', help='Input VCF file.')
    cmd_parser.add_argument('out_vcf', help='Output VCF file.')
    cmd_parser.add_argument('stats', help='Stats of the test VCF file.')
    cmd_parser.add_argument('model_dir', help='Directory containing the trained model.')
    cmd_parser.add_argument('--threads', type=int, default=1, help='Number of threads to use during prediction.')
    cmd_args = cmd_parser.parse_args()
    Classifier.run_classifier(cmd_args.in_vcf, cmd_args.out_vcf, cmd_args.stats, cmd_args.model_dir, threads=cmd_args.threads)
