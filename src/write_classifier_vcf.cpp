#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <htslib/vcf.h>
#include "parallel_vcf.h"

struct prediction_t {
    bool predicted = false;
    int8_t gt;
    bool force_missing_ref;
    float epr, hopr, expr;
    int8_t erefa, cnu;
};

template<class T> void read_value(std::ifstream& in, T& value) {
    in.read((char*)&value, sizeof(value));
    if (!in) throw std::runtime_error("Malformed prediction bundle.");
}

// The predictions by the index of their record in the VCF.
std::vector<prediction_t> load_predictions(const std::string& predictions_fname) {
    std::ifstream in(predictions_fname, std::ios::binary);
    if (!in) throw std::runtime_error("Failed to open " + predictions_fname + ".");
    char magic[8];
    in.read(magic, sizeof(magic));
    const char expected_magic[8] = {'S', 'V', 'P', 'R', 'E', 'D', '3', '\0'};
    if (!in || memcmp(magic, expected_magic, sizeof(magic)) != 0) throw std::runtime_error("Invalid prediction bundle.");
    uint64_t n_predictions;
    read_value(in, n_predictions);
    std::vector<prediction_t> predictions;
    for (uint64_t i = 0; i < n_predictions; i++) {
        uint64_t record_idx;
        int8_t force_missing_ref;
        prediction_t prediction;
        prediction.predicted = true;
        read_value(in, record_idx); read_value(in, prediction.gt); read_value(in, force_missing_ref); prediction.force_missing_ref = force_missing_ref;
        read_value(in, prediction.epr); read_value(in, prediction.hopr); read_value(in, prediction.expr); read_value(in, prediction.erefa); read_value(in, prediction.cnu);
        if (record_idx >= predictions.size()) predictions.resize(record_idx+1);
        predictions[record_idx] = prediction;
    }
    return predictions;
}

void add_format_header(bcf_hdr_t* hdr, const char* id, const char* type, const char* description) {
    int header_id = bcf_hdr_id2int(hdr, BCF_DT_ID, id);
    if (header_id >= 0 && bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, header_id)) return;
    std::string line = "##FORMAT=<ID=" + std::string(id) + ",Number=1,Type=" + type + ",Description=\"" + description + "\">";
    if (bcf_hdr_append(hdr, line.c_str()) != 0) throw std::runtime_error("Failed to add FORMAT/" + std::string(id) + " to the VCF header.");
}

void update_header(bcf_hdr_t* hdr, const std::string& training_set_sha256) {
    add_format_header(hdr, "EPR", "Float", "Probability of the SV existing in the sample, according to the ML model.");
    add_format_header(hdr, "HOPR", "Float", "Probability of an existing SV to be homozygous, according to the ML model.");
    add_format_header(hdr, "EXPR", "Float", "Probability of the SV to be represented exactly, according to the ML model.");
    add_format_header(hdr, "EREFA", "Integer", "Whether the EREFA-stage classifier requires the other allele to be reference.");
    add_format_header(hdr, "CNU", "Integer", "1 if the copy number of this DUP is unresolved according to the ML model: END and SVLEN describe the duplicated reference interval, but the inserted allele is likely more than twice (or less than half) as long. 0 otherwise.");
    if (training_set_sha256 != ".") {
        bcf_hdr_remove(hdr, BCF_HL_GEN, "SurVeyorTrainingSetSHA256");
        std::string line = "##SurVeyorTrainingSetSHA256=" + training_set_sha256;
        if (bcf_hdr_append(hdr, line.c_str()) != 0) throw std::runtime_error("Failed to add the training-set hash to the VCF header.");
    }
    if (bcf_hdr_sync(hdr) != 0) throw std::runtime_error("Failed to synchronize the VCF header.");
}

void set_genotype(bcf_hdr_t* hdr, bcf1_t* record, int gt, bool force_missing_ref) {
    int32_t values[2];
    values[0] = force_missing_ref ? bcf_gt_missing : bcf_gt_unphased(gt/2);
    values[1] = bcf_gt_unphased(gt >= 1 ? 1 : 0);
    if (bcf_update_genotypes(hdr, record, values, 2) != 0) throw std::runtime_error("Failed to update FORMAT/GT.");
}

void set_format_float(bcf_hdr_t* hdr, bcf1_t* record, const char* key, float value) {
    if (std::isnan(value)) bcf_float_set_missing(value);
    if (bcf_update_format_float(hdr, record, key, &value, 1) != 0) throw std::runtime_error("Failed to update FORMAT/" + std::string(key) + ".");
}

void set_format_int32(bcf_hdr_t* hdr, bcf1_t* record, const char* key, int value) {
    int32_t int_value = value < 0 ? bcf_int32_missing : value;
    if (bcf_update_format_int32(hdr, record, key, &int_value, 1) != 0) throw std::runtime_error("Failed to update FORMAT/" + std::string(key) + ".");
}

void clear_ml_fields(bcf_hdr_t* hdr, bcf1_t* record) {
    if (bcf_update_filter(hdr, record, NULL, 0) != 0) throw std::runtime_error("Failed to clear the VCF filters.");
    set_format_float(hdr, record, "EPR", NAN);
    set_format_float(hdr, record, "HOPR", NAN);
    set_format_float(hdr, record, "EXPR", NAN);
    set_format_int32(hdr, record, "EREFA", -1);
    if (bcf_update_format_int32(hdr, record, "CNU", NULL, 0) != 0) throw std::runtime_error("Failed to clear FORMAT/CNU.");
}

void apply_prediction(bcf_hdr_t* hdr, bcf1_t* record, const prediction_t& prediction) {
    set_genotype(hdr, record, prediction.gt, prediction.force_missing_ref);
    set_format_float(hdr, record, "EPR", prediction.epr);
    set_format_float(hdr, record, "HOPR", prediction.hopr);
    set_format_float(hdr, record, "EXPR", prediction.expr);
    set_format_int32(hdr, record, "EREFA", prediction.erefa);
    if (prediction.cnu >= 0) set_format_int32(hdr, record, "CNU", prediction.cnu);
}

void write_classifier_vcf(const std::string& input_fname, const std::string& predictions_fname, const std::string& output_fname, const std::string& training_set_sha256, int n_threads) {
    std::vector<prediction_t> predictions = load_predictions(predictions_fname);

    vcf_workers_t workers(n_threads);
    vcf_reader_t reader(input_fname, workers);
    bcf_hdr_t* hdr = reader.hdr.get();
    if (bcf_hdr_nsamples(hdr) != 1) throw std::runtime_error("The classifier VCF writer requires exactly one sample.");
    update_header(hdr, training_set_sha256);

    vcf_hdr_ptr_t output_header(bcf_hdr_dup(hdr), &bcf_hdr_destroy);
    if (!output_header) throw std::runtime_error("Failed to copy classifier header.");
    bcf_hdr_remove(output_header.get(), BCF_HL_FMT, "SVHPF");
    vcf_writer_t writer(output_fname, output_header.get(), workers);
    reader.read_indexed<vcf_lines_t>(
        [&](bcf_hdr_t*, bcf1_t* record, size_t record_idx, vcf_lines_t& lines) {
            if (record_idx < predictions.size() && predictions[record_idx].predicted) {
                clear_ml_fields(hdr, record);
                apply_prediction(hdr, record, predictions[record_idx]);
            }
            if (bcf_get_fmt(hdr, record, "SVHPF") && bcf_update_format_char(hdr, record, "SVHPF", nullptr, 0) != 0)
                throw std::runtime_error("Failed to remove internal HP evidence.");
            lines.add(hdr, record);
        },
        [&](vcf_lines_t& lines) { writer.write(lines); });
    writer.close();
}

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "Usage: write_classifier_vcf input.vcf.gz predictions.bin output.vcf.gz training_set_sha256 threads\n";
        return 1;
    }
    try {
        int n_threads = std::stoi(argv[5]);
        if (n_threads < 1) throw std::runtime_error("The number of threads must be positive.");
        write_classifier_vcf(argv[1], argv[2], argv[3], argv[4], n_threads);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
