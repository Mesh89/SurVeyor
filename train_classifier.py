import argparse, time
import numpy as np
import os
import pysam
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import defaultdict
import xgboost as xgb
from run_classifier import Classifier, CNU_MODELS, HP_DOSAGE_FEATURES
from training_manifest import build_training_manifest, write_training_manifest

cmd_parser = argparse.ArgumentParser(description='Train ML model.')
cmd_parser.add_argument('training_prefixes', help='Prefix of the training VCF and FP files.')
cmd_parser.add_argument('outdir')
cmd_parser.add_argument('--model_name', default='ALL', help='Restrict to this model.')
cmd_parser.add_argument('--threads', type=int, default=1, help='Number of threads to use for training.')
cmd_parser.add_argument('--cross-species', action='store_true', help='Use cross-species model.')
cmd_args = cmd_parser.parse_args()

MODEL_NAMES = (
    "HP", "DEL", "DEL_NOEXL", "DEL_LARGE", "DEL_LARGE_NOEXL", "DUP", "DUP_LARGE", "DUP_LARGE_NOEXL",
    "INS", "INS_TO_DUP", "INS_TO_DUP_LARGE",
)

def log(message):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)

def gt_alleles(gt):
    return gt.replace("|", "/").split("/")

def gt_has_alt(gt):
    return "1" in gt_alleles(gt)

def gt_is_known_positive(gt):
    alleles = gt_alleles(gt)
    return "1" in alleles and "." not in alleles

def gt_is_hom_alt(gt):
    alleles = gt_alleles(gt)
    return len(alleles) > 0 and all(allele == "1" for allele in alleles)

def gt_is_known_het(gt):
    alleles = gt_alleles(gt)
    return "." not in alleles and "1" in alleles and not gt_is_hom_alt(gt)

def gt_stage_label(gt):
    if gt == "0/1" or gt == "1/2":
        return 0
    if gt == "1/1":
        return 1
    raise RuntimeError(f"Unsupported GT-stage label: {gt}")

def gt_eref_label(gt):
    if gt == "0/1":
        return 1
    if gt == "1/2":
        return 0
    raise RuntimeError(f"Unsupported EREFA-stage label: {gt}")

def gt_has_alt_array(gts):
    return np.array([gt_has_alt(gt) for gt in gts])

def gt_is_known_positive_array(gts):
    return np.array([gt_is_known_positive(gt) for gt in gts])

def gt_is_known_het_array(gts):
    return np.array([gt_is_known_het(gt) for gt in gts])

def write_features_file(model_fname, features_names):
    features_fname = os.path.splitext(model_fname)[0] + ".features"
    with open(features_fname, "w") as f:
        for feature_name in features_names:
            f.write(feature_name + "\n")

def remove_model_artifacts(model_fname, importance_fname = None):
    artifact_fnames = [
        model_fname,
        os.path.splitext(model_fname)[0] + ".features",
    ]
    if importance_fname is not None:
        artifact_fnames.append(importance_fname)

    for artifact_fname in artifact_fnames:
        if os.path.exists(artifact_fname):
            os.remove(artifact_fname)

def make_classifier():
    if cmd_args.cross_species:
        return xgb.XGBClassifier(n_estimators=50, max_depth=7, min_child_weight=42, learning_rate=0.1, n_jobs=cmd_args.threads, random_state=42, tree_method='hist')
    return xgb.XGBClassifier(n_estimators=1000, max_depth=8, min_child_weight=16, learning_rate=0.1, n_jobs=cmd_args.threads, random_state=42, tree_method='hist')

TRAINING_BLOCK_ROWS = 8192

def save_training_sample(temp_root, data, gts, exact, cnu):
    sample_dir = tempfile.mkdtemp(dir=temp_root)
    paths = {}
    for model, values in data.items():
        path = os.path.join(sample_dir, model)
        # Prune on the original float64 values, including rows with missing GT.
        finite = np.isfinite(values)
        minimum = np.min(values, axis=0, where=finite, initial=np.inf)
        maximum = np.max(values, axis=0, where=finite, initial=-np.inf)
        known = gts[model] != "./."
        np.savez(path + ".npz", minimum=minimum, maximum=maximum, missing=~finite.all(axis=0),
                 gts=gts[model][known], exact=exact[model][known], cnu=cnu[model][known])
        # XGBoost consumes float32. Write in blocks to bound conversion memory.
        with open(path + ".bin", "wb") as output:
            for start in range(0, len(values), TRAINING_BLOCK_ROWS):
                block = slice(start, start + TRAINING_BLOCK_ROWS)
                values[block][known[block]].astype(np.float32).tofile(output)
        paths[model] = path
    return paths

def prepare_model(paths, n_features):
    minimum = np.full(n_features, np.inf)
    maximum = np.full(n_features, -np.inf)
    missing = np.zeros(n_features, dtype=bool)
    gts, exact, cnu = [], [], []
    for path in paths:
        with np.load(path + ".npz") as sample:
            minimum = np.minimum(minimum, sample["minimum"])
            maximum = np.maximum(maximum, sample["maximum"])
            missing |= sample["missing"]
            gts.append(sample["gts"])
            exact.append(sample["exact"])
            cnu.append(sample["cnu"])
    keep = np.flatnonzero(np.isfinite(minimum) & ((minimum != maximum) | missing))
    return keep, np.concatenate(gts), np.concatenate(exact), np.concatenate(cnu)

def fit_stage(classifier, paths, row_width, keep, mask, labels):
    # Keep sample and row order identical to the concatenated labels.
    with tempfile.TemporaryFile(dir=cmd_args.outdir) as stage:
        offset = 0
        for path in paths:
            with open(path + ".bin", "rb") as source:
                while True:
                    values = np.fromfile(source, dtype=np.float32, count=TRAINING_BLOCK_ROWS * row_width)
                    if not values.size:
                        break
                    values = values.reshape(-1, row_width)
                    if mask is not None:
                        rows = mask[offset:offset + len(values)]
                        offset += len(values)
                        values = values[rows]
                    np.ascontiguousarray(values[:, keep]).tofile(stage)
        features = np.memmap(stage, dtype=np.float32, mode="r", shape=(len(labels), len(keep)))
        classifier.fit(features, labels)

def write_extractor_feature_definitions(feature_dir, model_features):
    for model_name, feature_names in model_features.items():
        with open(os.path.join(feature_dir, model_name + ".features"), "w") as feature_file:
            for feature_name in feature_names:
                feature_file.write(feature_name + "\n")

def load_record_ids_by_key(vcf_fname):
    record_ids = dict()
    record_idxs = defaultdict(int)
    with pysam.VariantFile(vcf_fname) as vcf_reader:
        for record in vcf_reader.fetch():
            record_idx = record_idxs[record.rid]
            record_idxs[record.rid] += 1
            record_ids[(record.rid << 32) | record_idx] = record.id
    return record_ids

def extract_vcf_features(vcf_fname, stats_fname, gt_labels, feature_dir, temp_dir, extractor_threads, restrict_to_model_name = None):
    start_time = time.time()
    log(f"Extracting features from {vcf_fname} with {extractor_threads} thread(s)")
    feature_bundle_fname = os.path.join(temp_dir, os.path.basename(vcf_fname) + ".features.bin")
    command = [Classifier.get_extractor_path(), vcf_fname, stats_fname, feature_dir, feature_bundle_fname, str(extractor_threads)]
    extractor = subprocess.Popen(command)
    while True:
        try:
            returncode = extractor.wait(timeout=60)
            break
        except subprocess.TimeoutExpired:
            log(f"Still extracting features from {vcf_fname} ({time.time()-start_time:.0f}s elapsed)")
    if returncode != 0:
        raise subprocess.CalledProcessError(returncode, command)
    vcf_training_data, _, record_keys_by_model = Classifier.load_feature_bundle(feature_bundle_fname)
    record_ids = load_record_ids_by_key(vcf_fname)
    vcf_training_gts, vcf_training_exact, vcf_training_cnu = dict(), dict(), dict()
    for model_name, record_keys in record_keys_by_model.items():
        if restrict_to_model_name not in (None, "ALL") and model_name != restrict_to_model_name:
            continue
        model_gts, model_exact, model_cnu = [], [], []
        for record_key in record_keys:
            record_key = int(record_key)
            if record_key not in record_ids:
                raise RuntimeError(f"Could not match C++ feature row {record_key} to a record in {vcf_fname}")
            record_id = record_ids[record_key]
            label = gt_labels.get(record_id)
            if label is None:
                raise RuntimeError(f"Missing GT label for record {record_id} in {vcf_fname}")
            gt, exact, cnu = label
            model_gts.append(gt)
            model_exact.append(exact)
            model_cnu.append(cnu)
        vcf_training_gts[model_name] = np.array(model_gts)
        vcf_training_exact[model_name] = np.array(model_exact)
        vcf_training_cnu[model_name] = np.array(model_cnu)
    if restrict_to_model_name not in (None, "ALL"):
        vcf_training_data = {model_name: values for model_name, values in vcf_training_data.items() if model_name == restrict_to_model_name}
    n_variants = sum(len(model_data) for model_data in vcf_training_data.values())
    log(f"Extracted {n_variants} variants from {vcf_fname} across {len(vcf_training_data)} model(s) in {time.time()-start_time:.1f}s")
    return vcf_training_data, vcf_training_gts, vcf_training_exact, vcf_training_cnu

def select_gt(gt1, gt2):
    if gt1 == "./." and gt2 != "./.":
        return gt2
    if gt1 != "./." and gt2 == "./.":
        return gt1
    elif gt1 == gt2:
        return gt1
    else:
        return "./."

def read_gt_labels(file_path):
    if not os.path.exists(file_path):
        raise RuntimeError(f"Genotype labels file not found: {file_path}")
    gt_labels = dict()
    cnu_labels = dict()
    with open(file_path, 'r') as file:
        for line in file:
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 4:
                raise RuntimeError(f"Malformed genotype labels line in {file_path}: {' '.join(fields)}")
            id, gt, exact = fields[0], fields[1], int(fields[2])
            if fields[3] != ".":
                cnu = int(fields[3])
                cnu_labels[id] = cnu if cnu_labels.get(id, cnu) == cnu else -1
            cnu = cnu_labels.get(id, -1)
            if id not in gt_labels:
                gt_labels[id] = (gt, exact, cnu)
            else:
                prev_gt, prev_exact, _ = gt_labels[id]
                gt_labels[id] = (
                    select_gt(prev_gt, gt),
                    max(prev_exact, exact),
                    cnu,
                )
    return gt_labels

def process_vcf(training_prefix, feature_dir, temp_root, extractor_threads, restrict_to_model_name = None):
    start_time = time.time()
    log(f"Starting training prefix {training_prefix}")
    gt_labels = read_gt_labels(training_prefix + ".gts")
    log(f"Loaded {len(gt_labels)} genotype labels for {training_prefix}")
    with tempfile.TemporaryDirectory(prefix=".surveyor-training-features-", dir=temp_root) as temp_dir:
        vcf_training_data, vcf_training_gts, vcf_training_exact, vcf_training_cnu = extract_vcf_features(training_prefix + ".vcf.gz", training_prefix + ".stats", gt_labels, feature_dir, temp_dir, extractor_threads, restrict_to_model_name)
        if restrict_to_model_name in (None, "ALL", "INS_TO_DUP", "INS_TO_DUP_LARGE"):
            ins_to_dup_vcf_training_data, ins_to_dup_vcf_training_gts, ins_to_dup_vcf_training_exact, ins_to_dup_vcf_training_cnu = extract_vcf_features(training_prefix + ".INS_TO_DUP.vcf.gz", training_prefix + ".stats", gt_labels, feature_dir, temp_dir, extractor_threads, restrict_to_model_name)

            for model_name in ("INS_TO_DUP", "INS_TO_DUP_LARGE"):
                if model_name in ins_to_dup_vcf_training_data:
                    vcf_training_data[model_name] = ins_to_dup_vcf_training_data[model_name]
                    vcf_training_gts[model_name] = ins_to_dup_vcf_training_gts[model_name]
                    vcf_training_exact[model_name] = ins_to_dup_vcf_training_exact[model_name]
                    vcf_training_cnu[model_name] = ins_to_dup_vcf_training_cnu[model_name]

    n_variants = sum(len(model_data) for model_data in vcf_training_data.values())
    log(f"Processed training prefix {training_prefix}: {n_variants} variants in {time.time()-start_time:.1f}s")
    return save_training_sample(temp_root, vcf_training_data, vcf_training_gts, vcf_training_exact, vcf_training_cnu)

def main(temp_root):
    import multiprocessing
    multiprocessing.set_start_method("spawn", force=True)  # optional but recommended

    training_prefixes = cmd_args.training_prefixes.split(",")
    restrict_to_model_name = None if cmd_args.model_name == "ALL" else cmd_args.model_name
    training_manifest = build_training_manifest(
        training_prefixes,
        model_name=cmd_args.model_name,
        cross_species=cmd_args.cross_species,
    )

    if default_feature_names[-len(HP_DOSAGE_FEATURES):] != HP_DOSAGE_FEATURES:
        raise RuntimeError("Rebuild extract_features with the HP dosage features.")
    base_names = default_feature_names[:-len(HP_DOSAGE_FEATURES)]
    model_features = {name: default_feature_names if name == "HP" else base_names for name in MODEL_NAMES}
    log(f"Loaded {len(base_names)} base features and {len(HP_DOSAGE_FEATURES)} HP genotype features")
    n_workers = min(cmd_args.threads, len(training_prefixes))
    extractor_threads = max(1, cmd_args.threads // n_workers)
    log(f"Processing {len(training_prefixes)} training prefixes with {n_workers} worker(s) and {extractor_threads} extractor thread(s) per worker")
    processed_samples = [None] * len(training_prefixes)
    with tempfile.TemporaryDirectory(prefix=".surveyor-training-feature-defs-", dir=cmd_args.outdir) as feature_dir:
        write_extractor_feature_definitions(feature_dir, model_features)
        with ProcessPoolExecutor(max_workers=n_workers) as executor:
            future_to_sample = {
                executor.submit(process_vcf, prefix, feature_dir, temp_root, extractor_threads, restrict_to_model_name): (sample_index, prefix)
                for sample_index, prefix in enumerate(training_prefixes)
            }
            log(f"Submitted all {len(future_to_sample)} training prefixes")
            n_completed = 0
            for future in as_completed(future_to_sample):
                sample_index, prefix = future_to_sample[future]
                try:
                    processed_samples[sample_index] = future.result()
                    n_completed += 1
                    log(f"Collected training prefix {prefix} ({n_completed}/{len(training_prefixes)})")
                except Exception as e:
                    raise RuntimeError(f"Failed while processing training prefix: {prefix}") from e
            del future
            future_to_sample.clear()
            log("All training prefixes collected; shutting down worker processes")

    training_data = defaultdict(list)
    for sample in processed_samples:
        for model, path in sample.items():
            training_data[model].append(path)

    yes_or_no_outdir = os.path.join(cmd_args.outdir, "yes_or_no")
    os.makedirs(yes_or_no_outdir, exist_ok=True)

    gts_outdir = os.path.join(cmd_args.outdir, "gts")
    os.makedirs(gts_outdir, exist_ok=True)

    eref_outdir = os.path.join(cmd_args.outdir, "eref")
    os.makedirs(eref_outdir, exist_ok=True)

    exact_outdir = os.path.join(cmd_args.outdir, "exact")
    os.makedirs(exact_outdir, exist_ok=True)

    cnu_outdir = os.path.join(cmd_args.outdir, "cnu")
    os.makedirs(cnu_outdir, exist_ok=True)

    manifest_path = write_training_manifest(cmd_args.outdir, training_manifest)
    print(f"Wrote training manifest to {manifest_path}")

    for model_name, paths in training_data.items():
        start_time = time.time()
        log(f"Preparing model {model_name} from {len(paths)} samples")
        row_width = len(model_features[model_name])
        keep_indices, gts, exact, cnu = prepare_model(paths, row_width)
        # Prune base columns as before. Only the HP genotype model gets the dosage suffix.
        keep_indices = keep_indices[keep_indices < len(base_names)]
        gt_indices = np.concatenate((keep_indices, np.arange(len(base_names), row_width)))
        gt_names = [model_features[model_name][i] for i in gt_indices]
        if len(keep_indices) == 0:
            raise RuntimeError(f"Model {model_name} has no usable features after pruning.")
        features_names = [base_names[i] for i in keep_indices]
        if len(gts) == 0:
            raise RuntimeError(f"Model {model_name} has no non-missing training examples.")

        end_time = time.time()
        print(f"Preprocessing for model {model_name} took {end_time - start_time} seconds")

        training_labels = (gts != "0/0").astype(np.int32)
        unique_labels = np.unique(training_labels)
        if len(unique_labels) == 1:
            raise RuntimeError(f"Only one label ({unique_labels[0]}) present in yes/no training data for model {model_name}. Cannot train the first-stage classifier.")

        start_time = time.time()
        log(f"Training yes/no classifier for {model_name} on {len(gts)} variants and {len(features_names)} features")
        classifier = make_classifier()
        fit_stage(classifier, paths, row_width, keep_indices, None, training_labels)
        log(f"Finished yes/no classifier for {model_name} in {time.time()-start_time:.1f}s")

        importances = classifier.feature_importances_
        indices = np.argsort(importances)[::-1]
        with open(os.path.join(yes_or_no_outdir, model_name + ".importance.txt"), 'w') as f:
            for i in range(len(features_names)):
                f.write("%d. %s (%f)\n" % (i + 1, features_names[indices[i]], importances[indices[i]]))

        model_fname = os.path.join(yes_or_no_outdir, model_name + ".ubj")
        classifier.save_model(model_fname)
        write_features_file(model_fname, features_names)

        known_positive_mask = gt_is_known_positive_array(gts)
        positive_training_labels = np.array([gt_stage_label(gt) for gt in gts[known_positive_mask]], dtype=np.int32)

        if len(positive_training_labels) == 0:
            raise RuntimeError(f"No known positive training examples found for model {model_name}. Cannot train the GT-stage classifier.")

        unique_labels = np.unique(positive_training_labels)
        if len(unique_labels) == 1:
            raise RuntimeError(f"Only one label ({unique_labels[0]}) present in positive training data for model {model_name}. Cannot train the GT-stage classifier.")

        unique, counts = np.unique(positive_training_labels, return_counts=True)

        gt_start_time = time.time()
        log(f"Training GT classifier for {model_name} on {len(positive_training_labels)} positive variants")
        classifier = make_classifier()
        fit_stage(classifier, paths, row_width, gt_indices, known_positive_mask, positive_training_labels)
        log(f"Finished GT classifier for {model_name} in {time.time()-gt_start_time:.1f}s")

        model_fname = os.path.join(gts_outdir, model_name + ".ubj")
        importance_fname = os.path.join(gts_outdir, model_name + ".importance.txt")
        remove_model_artifacts(model_fname, importance_fname)

        importances = classifier.feature_importances_
        indices = np.argsort(importances)[::-1]
        with open(importance_fname, 'w') as f:
            for i in range(len(gt_names)):
                f.write("%d. %s (%f)\n" % (i + 1, gt_names[indices[i]], importances[indices[i]]))

        classifier.save_model(model_fname)
        write_features_file(model_fname, gt_names)

        known_het_mask = gt_is_known_het_array(gts)
        eref_training_labels = np.array(
            [gt_eref_label(gt) for gt in gts[known_het_mask]],
            dtype=np.int32
        )

        eref_stage_classes = np.unique(eref_training_labels)
        model_fname = os.path.join(eref_outdir, model_name + ".ubj")
        importance_fname = os.path.join(eref_outdir, model_name + ".importance.txt")
        remove_model_artifacts(model_fname, importance_fname)

        if len(eref_stage_classes) >= 2:
            write_features_file(model_fname, features_names)
            eref_start_time = time.time()
            log(f"Training EREFA classifier for {model_name} on {len(eref_training_labels)} heterozygous variants")
            classifier = make_classifier()
            fit_stage(classifier, paths, row_width, keep_indices, known_het_mask, eref_training_labels)
            log(f"Finished EREFA classifier for {model_name} in {time.time()-eref_start_time:.1f}s")

            importances = classifier.feature_importances_
            indices = np.argsort(importances)[::-1]
            with open(importance_fname, 'w') as f:
                for i in range(len(features_names)):
                    f.write("%d. %s (%f)\n" % (i + 1, features_names[indices[i]], importances[indices[i]]))

            classifier.save_model(model_fname)

        if model_name == "HP" or model_name.startswith("DEL") or model_name.startswith("INS"):
            exact_start_time = time.time()
            positive_mask = gt_has_alt_array(gts)
            exact_training_labels = exact[positive_mask].astype(int)

            if len(exact_training_labels) == 0:
                raise RuntimeError(f"No positive {model_name} examples found. Cannot train exact-stage classifier.")

            unique_labels = np.unique(exact_training_labels)
            if len(unique_labels) == 1:
                raise RuntimeError(
                    f"Only one exact label ({unique_labels[0]}) present in {model_name} training data. "
                    "Cannot train the exact-stage classifier."
                )

            n_exact = np.sum(exact_training_labels == 1)
            n_inexact = np.sum(exact_training_labels == 0)
	            
            log(f"Training exact classifier for {model_name} on {len(exact_training_labels)} positive variants ({n_exact} exact, {n_inexact} inexact)")
            classifier = make_classifier()
            fit_stage(classifier, paths, row_width, keep_indices, positive_mask, exact_training_labels)
            log(f"Finished exact classifier for {model_name} in {time.time()-exact_start_time:.1f}s")

            importances = classifier.feature_importances_
            indices = np.argsort(importances)[::-1]
            with open(os.path.join(exact_outdir, model_name + ".importance.txt"), "w") as f:
                for i in range(len(features_names)):
                    f.write("%d. %s (%f)\n" % (i + 1, features_names[indices[i]], importances[indices[i]]))

            model_fname = os.path.join(exact_outdir, model_name + ".ubj")
            classifier.save_model(model_fname)
            write_features_file(model_fname, features_names)
            exact_end_time = time.time()

        if model_name in CNU_MODELS:
            cnu_start_time = time.time()
            model_fname = os.path.join(cnu_outdir, model_name + ".ubj")
            importance_fname = os.path.join(cnu_outdir, model_name + ".importance.txt")
            remove_model_artifacts(model_fname, importance_fname)

            cnu_mask = gt_has_alt_array(gts) & (cnu >= 0)
            cnu_training_labels = cnu[cnu_mask]

            if len(cnu_training_labels) == 0:
                raise RuntimeError(f"No positive {model_name} examples with known CNU labels found. Cannot train the CNU-stage classifier.")

            unique_labels = np.unique(cnu_training_labels)
            if len(unique_labels) == 1:
                raise RuntimeError(
                    f"Only one CNU label ({unique_labels[0]}) present in {model_name} training data. "
                    "Cannot train the CNU-stage classifier."
                )

            n_unresolved = np.sum(cnu_training_labels == 1)
            log(f"Training CNU classifier for {model_name} on {len(cnu_training_labels)} positive variants ({n_unresolved} with unresolved copy number)")
            classifier = xgb.XGBClassifier(n_estimators=600, max_depth=6, learning_rate=0.05, subsample=0.8, colsample_bytree=0.6, n_jobs=cmd_args.threads, random_state=0, tree_method='hist')
            fit_stage(classifier, paths, row_width, keep_indices, cnu_mask, cnu_training_labels)
            log(f"Finished CNU classifier for {model_name} in {time.time()-cnu_start_time:.1f}s")

            importances = classifier.feature_importances_
            indices = np.argsort(importances)[::-1]
            with open(importance_fname, 'w') as f:
                for i in range(len(features_names)):
                    f.write("%d. %s (%f)\n" % (i + 1, features_names[indices[i]], importances[indices[i]]))

            classifier.save_model(model_fname)
            write_features_file(model_fname, features_names)

        end_time = time.time()
        print(f"Training for model {model_name} took {end_time - start_time} seconds")
        for path in paths:
            os.remove(path + ".bin")
            os.remove(path + ".npz")

if __name__ == '__main__':
    os.makedirs(cmd_args.outdir, exist_ok=True)
    default_feature_names = Classifier.get_default_feature_names()
    with tempfile.TemporaryDirectory(prefix=".surveyor-training-", dir=cmd_args.outdir) as temp_root:
        main(temp_root)
