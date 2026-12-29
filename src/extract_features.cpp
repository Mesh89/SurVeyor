#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dirent.h>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <unistd.h>

#include <htslib/vcf.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/tbx.h>
#include "../libs/cptl_stl.h"

const double NAN_VALUE = std::numeric_limits<double>::quiet_NaN();
const int GENOTYPE_CONSENSUS_EXTENSION = 500;
const bool USE_HP_SPECIFIC_PATH = true;

using stats_t = std::unordered_map<std::string, std::unordered_map<std::string, int>>;
using features_t = std::unordered_map<std::string, double>;

const std::vector<std::string>& default_feature_names() {
    static const std::vector<std::string> names = {
        "START_STOP_DIST", "SVLEN", "SVINSLEN", "EDIT_DISTANCE", "SV_REF_PREFIX_A_RATIO", "SV_REF_PREFIX_C_RATIO", "SV_REF_PREFIX_G_RATIO", "SV_REF_PREFIX_T_RATIO",
        "MAX_SV_REF_PREFIX_BASE_RATIO", "SV_REF_SUFFIX_A_RATIO", "SV_REF_SUFFIX_C_RATIO", "SV_REF_SUFFIX_G_RATIO", "SV_REF_SUFFIX_T_RATIO", "MAX_SV_REF_SUFFIX_BASE_RATIO",
        "LEFT_ANCHOR_A_RATIO", "LEFT_ANCHOR_C_RATIO", "LEFT_ANCHOR_G_RATIO", "LEFT_ANCHOR_T_RATIO", "MAX_LEFT_ANCHOR_BASE_RATIO", "LEFT_FLANKING_A_RATIO_50",
        "LEFT_FLANKING_C_RATIO_50", "LEFT_FLANKING_G_RATIO_50", "LEFT_FLANKING_T_RATIO_50", "MAX_LEFT_FLANKING_BASE_RATIO_50", "LEFT_FLANKING_A_RATIO_100",
        "LEFT_FLANKING_C_RATIO_100", "LEFT_FLANKING_G_RATIO_100", "LEFT_FLANKING_T_RATIO_100", "MAX_LEFT_FLANKING_BASE_RATIO_100", "LEFT_FLANKING_A_RATIO_500",
        "LEFT_FLANKING_C_RATIO_500", "LEFT_FLANKING_G_RATIO_500", "LEFT_FLANKING_T_RATIO_500", "MAX_LEFT_FLANKING_BASE_RATIO_500", "RIGHT_ANCHOR_A_RATIO", "RIGHT_ANCHOR_C_RATIO",
        "RIGHT_ANCHOR_G_RATIO", "RIGHT_ANCHOR_T_RATIO", "MAX_RIGHT_ANCHOR_BASE_RATIO", "RIGHT_FLANKING_A_RATIO_50", "RIGHT_FLANKING_C_RATIO_50", "RIGHT_FLANKING_G_RATIO_50",
        "RIGHT_FLANKING_T_RATIO_50", "MAX_RIGHT_FLANKING_BASE_RATIO_50", "RIGHT_FLANKING_A_RATIO_100", "RIGHT_FLANKING_C_RATIO_100", "RIGHT_FLANKING_G_RATIO_100",
        "RIGHT_FLANKING_T_RATIO_100", "MAX_RIGHT_FLANKING_BASE_RATIO_100", "RIGHT_FLANKING_A_RATIO_500", "RIGHT_FLANKING_C_RATIO_500", "RIGHT_FLANKING_G_RATIO_500",
        "RIGHT_FLANKING_T_RATIO_500", "MAX_RIGHT_FLANKING_BASE_RATIO_500", "INS_PREFIX_A_RATIO", "INS_PREFIX_C_RATIO", "INS_PREFIX_G_RATIO", "INS_PREFIX_T_RATIO",
        "MAX_INS_PREFIX_BASE_COUNT_RATIO", "INS_SUFFIX_A_RATIO", "INS_SUFFIX_C_RATIO", "INS_SUFFIX_G_RATIO", "INS_SUFFIX_T_RATIO", "MAX_INS_SUFFIX_BASE_COUNT_RATIO",
        "INS_SEQ_COV_PREFIX_LEN", "INS_SEQ_COV_SUFFIX_LEN", "EXP_ALT_READS_FREQ1", "EXP_ALT_READS_FREQ2", "REF1_HP_LEN", "REF2_HP_LEN", "ALT1_HP_LEN", "ALT2_HP_LEN", "ASS1_LEFT_RATIO", "ASS1_RIGHT_RATIO",
        "ASS2_LEFT_RATIO", "ASS2_RIGHT_RATIO", "AAS_ARS_DIFF_TO_LEN", "AAS_AUXRS_DIFF_TO_LEN", "AAS_AUXRS_DIFF_TO_EAG", "EAG", "EAG2", "AAS_IMAUX_TO_LEN", "AL_MINUS_AAS_IMAUX", "ASSC1_IA_RATIO", "ASSC2_IA_RATIO", "ASSC1_IA_DIFF", "ASSC2_IA_DIFF", "AL1", "AL2", "AL", "XASS1_LEFT_RATIO",
        "XASS1_RIGHT_RATIO", "XASS2_LEFT_RATIO", "XASS2_RIGHT_RATIO", "XAAS_XARS_DIFF_TO_LEN", "XASSC1_IA_RATIO", "XASSC2_IA_RATIO", "XASSC1_IA_DIFF", "XASSC2_IA_DIFF", "XAL1",
        "XAL2", "XAL", "AJU_OVER_DEPTH", "AJU_FRAC", "MDLF", "MDSP", "MDSF", "MDRF", "MDSP_OVER_MDLF", "MDSF_OVER_MDRF", "MDLFHQ", "MDSPHQ", "MDSFHQ", "MDRFHQ", "MDSP_OVER_MDLF_HQ", "MDSF_OVER_MDRF_HQ",
        "MDLC", "MDRC", "MDLCHQ", "MDRCHQ", "TD", "AR1", "AR1_ADJ", "AR1C", "AR1C_ADJ", "AR1C_RATIO", "AR1CmQ", "AR1CMQ", "AR1CHQ", "AR1C_HQ_RATIO", "AR2", "AR2_ADJ", "AR2C",
        "AR2C_ADJ", "AR2C_RATIO", "AR2CmQ", "AR2CMQ", "AR2CHQ", "AR2C_HQ_RATIO", "AR1E", "AR1EmQ", "AR1EMQ", "AR1E_HQ_RATIO", "AR1E_RATIO", "AR2E", "AR2EmQ", "AR2EMQ",
        "AR2E_HQ_RATIO", "AR2E_RATIO", "AR1CE", "AR1CEmQ", "AR1CEMQ", "AR1CE_HQ_RATIO", "AR1CE_RATIO", "AR2CE", "AR2CEmQ", "AR2CEMQ", "AR2CE_HQ_RATIO", "AR2CE_RATIO", "AR1HPMODE",
        "AR1CHPMODE", "AR1CHPIQR", "AR1HPMODE_AR1CHPMODE_DIFF", "AR1HPMODE_ALTLEN_DIFF", "AR1CHPMODE_ALTLEN_DIFF", "AR1CHPmQ", "AR1CHPMQ", "AR1CHPAQ", "AR1CHPSQ", "AR1HP5PMR",
        "AR1HP3PMR", "MAXARCD", "MAXARCED", "MAXARED", "RR1", "RR1C", "RR1CmQ", "RR1CMQ", "RR1C_HQ_RATIO", "RR1E", "RR1EmQ", "RR1EMQ", "RR1E_HQ_RATIO", "RR1E_RATIO", "RR1CE",
        "RR1CEmQ", "RR1CEMQ", "RR1CE_HQ_RATIO", "RR1CE_RATIO", "RR1HPMODE", "RR1CHPMODE", "RR1CHPIQR", "RR1HPMODE_RR1CHPMODE_DIFF", "RR1HPMODE_REFLEN_DIFF",
        "RR1CHPMODE_REFLEN_DIFF", "RR1CHPmQ", "RR1CHPMQ", "RR1CHPAQ", "RR1CHPSQ", "RR1HP5PMR", "RR1HP3PMR", "RR2", "RR2C", "RR2CmQ", "RR2CMQ", "RR2C_HQ_RATIO", "RR2E", "RR2EmQ",
        "RR2EMQ", "RR2E_HQ_RATIO", "RR2E_RATIO", "RR2CE", "RR2CEmQ", "RR2CEMQ", "RR2CE_HQ_RATIO", "RR2CE_RATIO", "MAXRRCD", "MAXRRCED", "MAXRRED", "OAR1", "OAR2",
        "OAR1MAX_OVER_OAR1", "OAR2MAX_OVER_OAR2", "OAR1MAX_OVER_OTHER1_AR", "OAR2MAX_OVER_OTHER2_AR", "OTHER1_AR", "OTHER2_AR", "OTHER1_ARC", "OTHER2_ARC", "OTHER1_ARCHQ", "OTHER2_ARCHQ", "OTHER1_ARE", "OTHER2_ARE",
        "OTHER_HP_GENOTYPED", "OTHER1_MIN_ARCHQ", "OTHER2_MIN_ARCHQ", "OTHER1_MIN_AR_OVER_NAR", "OTHER2_MIN_AR_OVER_NAR",
        "OTHER1_AR1_OVER_RR1", "OTHER1_AR1CMHQSPAN_1", "OTHER1_AR1CMHQSPAN_2", "OTHER2_AR1_OVER_RR1", "OTHER2_AR1CMHQSPAN_1", "OTHER2_AR1CMHQSPAN_2",
        "OTHER1_MIN_ARC_OVER_NARC", "OTHER2_MIN_ARC_OVER_NARC", "OTHER1_MIN_ARE_OVER_NARE", "OTHER2_MIN_ARE_OVER_NARE", "OTHER1_AAS_ARS_DIFF_TO_LEN", "OTHER2_AAS_ARS_DIFF_TO_LEN",
        "OTHER1_XAAS_XARS_DIFF_TO_LEN", "OTHER2_XAAS_XARS_DIFF_TO_LEN", "OAR1C", "OAR2C", "OAR1CHQ", "OAR2CHQ", "OAR1C_HQ_RATIO", "OAR2C_HQ_RATIO", "OAR1E", "OAR2E", "NAR1",
        "NAR2", "NAR1C", "NAR2C", "NAR1CHQ", "NAR2CHQ", "NAR1C_HQ_RATIO", "NAR2C_HQ_RATIO", "NAR1CE", "NAR2CE", "NAR1E", "NAR2E", "ER1_DEVIATION", "ER2_DEVIATION", "ER_HQ_RATIO",
        "AR1CMSPAN_1", "AR1CMSPAN_2", "AR1CMHQSPAN_1", "AR1CMHQSPAN_2", "AR2CMSPAN_1", "AR2CMSPAN_2", "AR2CMHQSPAN_1", "AR2CMHQSPAN_2", "RR1CMSPAN_1", "RR1CMSPAN_2",
        "RR1CMHQSPAN_1", "RR1CMHQSPAN_2", "RR2CMSPAN_1", "RR2CMSPAN_2", "RR2CMHQSPAN_1", "RR2CMHQSPAN_2", "AR1_RR1_CAS_Z_SCORE", "AR2_RR2_CAS_Z_SCORE", "AR1_RR1_CAQ_Z_SCORE", "AR2_RR2_CAQ_Z_SCORE", "AR1_OVER_RR1",
        "AR2_OVER_RR2", "AR1C_OVER_RR1C", "AR2C_OVER_RR2C", "AR1CE_OVER_RR1CE", "AR2CE_OVER_RR2CE", "AR1E_OVER_RR1E", "AR2E_OVER_RR2E", "AR1_OVER_OAR1", "AR2_OVER_OAR2",
        "AR1C_OVER_OAR1C", "AR2C_OVER_OAR2C", "AR1CE_OVER_OAR1E", "AR2CE_OVER_OAR2E", "AR1E_OVER_OAR1E", "AR2E_OVER_OAR2E", "OAR1_OVER_NAR1", "OAR2_OVER_NAR2", "OAR1C_OVER_NAR1C",
        "OAR2C_OVER_NAR2C", "OAR1E_OVER_NAR1CE", "OAR2E_OVER_NAR2CE", "OAR1E_OVER_NAR1E", "OAR2E_OVER_NAR2E", "OAR1_OVER_TOTAL1", "OAR2_OVER_TOTAL2", "OAR1C_OVER_TOTAL1C",
        "OAR2C_OVER_TOTAL2C", "OAR1E_OVER_TOTAL1CE", "OAR2E_OVER_TOTAL2CE", "OAR1E_OVER_TOTAL1E", "OAR2E_OVER_TOTAL2E", "ORR1_RATIO", "ORR2_RATIO", "ORR1C_RATIO", "ORR2C_RATIO",
        "ORR1E_RATIO", "ORR2E_RATIO", "AR1_OVER_NAR1", "AR2_OVER_NAR2", "AR1C_OVER_NAR1C", "AR2C_OVER_NAR2C", "AR1CE_OVER_NAR1CE", "AR2CE_OVER_NAR2CE", "AR1E_OVER_NAR1E",
        "AR2E_OVER_NAR2E", "KS_PVAL", "SIZE_NORM", "ASP1", "ASP1HQ_1", "ASP1HQ_2", "ASP1HQ_1_RATIO", "ASP1HQ_2_RATIO", "ASP2", "ASP2HQ_1", "ASP2HQ_2", "ASP2HQ_1_RATIO",
        "ASP2HQ_2_RATIO", "ASP1_ASP2_RATIO", "ASP1mQ_1", "ASP1mQ_2", "ASP1MQ_1", "ASP1MQ_2", "ASP1SPAN_1", "ASP1SPAN_2", "ASP2mQ_1", "ASP2mQ_2", "ASP2MQ_1", "ASP2MQ_2",
        "ASP2SPAN_1", "ASP2SPAN_2", "ASP1_OVER_RSP1", "ASP2_OVER_RSP2", "ASP1_RSP1_1_NM_Z_SCORE", "ASP1_RSP1_2_NM_Z_SCORE", "ASP2_RSP2_1_NM_Z_SCORE", "ASP2_RSP2_2_NM_Z_SCORE",
        "RSP1", "RSP1HQ_1", "RSP1HQ_2", "RSP2", "RSP2HQ_1", "RSP2HQ_2", "RSP1mQ_1", "RSP1mQ_2", "RSP1MQ_1", "RSP1MQ_2", "RSP2mQ_1", "RSP2mQ_2", "RSP2MQ_1", "RSP2MQ_2", "NSP1",
        "NSP1HQ_1", "NSP1HQ_2", "NSP2", "NSP2HQ_1", "NSP2HQ_2", "NSP1mQ_1", "NSP1mQ_2", "NSP1MQ_1", "NSP1MQ_2", "NSP2mQ_1", "NSP2mQ_2", "NSP2MQ_1", "NSP2MQ_2",
        "ASP1_NSP1_1_NM_Z_SCORE", "ASP1_NSP1_2_NM_Z_SCORE", "ASP2_NSP2_1_NM_Z_SCORE", "ASP2_NSP2_2_NM_Z_SCORE", "SSP1HQ_1", "SSP1HQ_2", "SSP2HQ_1", "SSP2HQ_2", "SSP1mQ_1",
        "SSP1mQ_2", "SSP1MQ_1", "SSP1MQ_2", "SSP2mQ_1", "SSP2mQ_2", "SSP2MQ_1", "SSP2MQ_2", "SSP1_RSP1_1_NM_Z_SCORE", "SSP1_RSP1_2_NM_Z_SCORE", "SSP2_RSP2_1_NM_Z_SCORE",
        "SSP2_RSP2_2_NM_Z_SCORE",
        "HP_RUN_S_NORM",
        "ADJ_HP_LEN", "ADJ_HP_EXPOSED_ALT_SHARE", "ADJ_HP_CLEAN_ALT_FRAC",
        "OTHER1_SAME_UNIT",
        "OTHER1_POS_DIST", "OTHER2_POS_DIST",
        "SAME_EDIT_FRAC1", "SAME_EDIT_FRAC2", "OAR1OVL_FRAC", "OAR2OVL_FRAC",
        "HP_HOM_POSTERIOR", "HP_HOM_LOGLIK_DIFF", "HP_EFFECTIVE_DEPTH",
    };
    return names;
}


struct alt_read_metrics_t {
    double ar1, ar2, ar1c, ar2c, ar1chq, ar2chq, ar1e, ar2e;
    bool hp_genotyped;
    std::string chrom;
    int64_t start, stop;
    double nar1, nar2, nar1c, nar2c, nar1e, nar2e;
    double xaas_xars_diff_to_len;
    bool has_extension_evidence;
    double aas_ars_diff_to_len;
    bool has_assembly_evidence;
    std::string repeat_unit;
    double ar1_over_rr1;
    std::pair<double, double> ar1cmhqspan;

    double ar(int bp_idx) const { return bp_idx == 0 ? ar1 : ar2; }
    double arc(int bp_idx) const { return bp_idx == 0 ? ar1c : ar2c; }
    double archq(int bp_idx) const { return bp_idx == 0 ? ar1chq : ar2chq; }
    double are(int bp_idx) const { return bp_idx == 0 ? ar1e : ar2e; }
};

struct selected_alt_read_metrics_t {
    double ar, arc, archq, are, hp_genotyped, min_archq, min_ar_over_nar, min_arc_over_narc, min_are_over_nare, xaas_xars_diff_to_len, aas_ars_diff_to_len;
    const std::string* repeat_unit;
    bool found;
    int64_t start;
    double ar1_over_rr1;
    std::pair<double, double> ar1cmhqspan;
};

struct model_data_t {
    std::vector<std::string> feature_names;
    std::vector<uint64_t> variant_ids;
    std::vector<uint64_t> record_keys;
    std::vector<double> values;
};

std::vector<std::string> split(const std::string& str, char delim) {
    std::vector<std::string> fields;
    size_t start = 0;
    while (true) {
        size_t end = str.find(delim, start);
        fields.push_back(str.substr(start, end == std::string::npos ? end : end-start));
        if (end == std::string::npos) break;
        start = end+1;
    }
    return fields;
}

stats_t load_stats(const std::string& fname) {
    std::ifstream in(fname);
    if (!in) throw std::runtime_error("Failed to open stats file " + fname + ".");
    stats_t stats;
    std::string stat, key;
    int value;
    while (in >> stat >> key >> value) stats[stat][key] = value;
    return stats;
}

int get_stat(const stats_t& stats, const std::string& stat, const std::string& chrom) {
    auto stat_it = stats.find(stat);
    if (stat_it == stats.end()) throw std::runtime_error("Missing statistic " + stat + ".");
    auto chrom_it = stat_it->second.find(chrom);
    if (chrom_it != stat_it->second.end()) return chrom_it->second;
    auto default_it = stat_it->second.find(".");
    if (default_it == stat_it->second.end()) throw std::runtime_error("Missing statistic " + stat + " for " + chrom + ".");
    return default_it->second;
}

bool has_format(bcf_hdr_t* hdr, bcf1_t* record, const char* key) {
    return bcf_get_fmt(hdr, record, key) != NULL;
}

bool has_info(bcf_hdr_t* hdr, bcf1_t* record, const char* key) {
    return bcf_get_info(hdr, record, key) != NULL;
}

std::vector<double> get_format_numbers(bcf_hdr_t* hdr, bcf1_t* record, const char* key, const std::vector<double>& defaults) {
    int id = bcf_hdr_id2int(hdr, BCF_DT_ID, key);
    if (id < 0 || !has_format(hdr, record, key)) return defaults;
    int type = bcf_hdr_id2type(hdr, BCF_HL_FMT, id);
    std::vector<double> values;
    if (type == BCF_HT_INT) {
        int32_t* data = NULL;
        int ndata = 0;
        int n = bcf_get_format_int32(hdr, record, key, &data, &ndata);
        for (int i = 0; i < n && data[i] != bcf_int32_vector_end; i++) values.push_back(data[i] == bcf_int32_missing ? (i < defaults.size() ? defaults[i] : defaults.back()) : data[i]);
        free(data);
    } else if (type == BCF_HT_REAL) {
        float* data = NULL;
        int ndata = 0;
        int n = bcf_get_format_float(hdr, record, key, &data, &ndata);
        for (int i = 0; i < n && !bcf_float_is_vector_end(data[i]); i++) values.push_back(bcf_float_is_missing(data[i]) ? (i < defaults.size() ? defaults[i] : defaults.back()) : data[i]);
        free(data);
    }
    return values.empty() ? defaults : values;
}

double get_format_number(bcf_hdr_t* hdr, bcf1_t* record, const char* key, double default_value, double norm_factor = 1.0) {
    return get_format_numbers(hdr, record, key, {default_value})[0]/norm_factor;
}

bool has_legacy_orr_counts(const bcf_hdr_t* hdr) {
    bcf_hrec_t* line = bcf_hdr_get_hrec(hdr, BCF_HL_FMT, "ID", "ORR1", NULL);
    if (line == NULL) return false;
    int idx = bcf_hrec_find_key(line, "Description");
    return idx >= 0 && std::strstr(line->vals[idx], "supporting breakpoint 1 of the REF allele of this SV that also support another variant") != NULL;
}

std::vector<double> get_format_numbers(bcf_hdr_t* hdr, bcf1_t* record, const char* key, std::initializer_list<double> defaults) {
    std::vector<double> default_values(defaults);
    std::vector<double> values = get_format_numbers(hdr, record, key, default_values);
    if (values.size() < default_values.size()) values.resize(default_values.size(), default_values.back());
    return values;
}

std::vector<double> get_count_numbers(bcf_hdr_t* hdr, bcf1_t* record, const char* key, double factor, std::initializer_list<double> defaults) {
    std::vector<double> default_values(defaults);
    std::vector<double> values = get_format_numbers(hdr, record, key, std::vector<double>(default_values.size(), NAN_VALUE));
    for (size_t i = 0; i < values.size(); i++) values[i] = std::isnan(values[i]) ? (i < default_values.size() ? default_values[i] : default_values.back()) : std::nearbyint(values[i]*factor);
    if (values.size() < default_values.size()) values.resize(default_values.size(), default_values.back());
    return values;
}

double get_count_number(bcf_hdr_t* hdr, bcf1_t* record, const char* key, double factor, double default_value, double norm_factor = 1.0) {
    return get_count_numbers(hdr, record, key, factor, {default_value})[0]/norm_factor;
}

std::vector<double> get_info_numbers(bcf_hdr_t* hdr, bcf1_t* record, const char* key) {
    int id = bcf_hdr_id2int(hdr, BCF_DT_ID, key);
    if (id < 0 || !has_info(hdr, record, key)) return {};
    int type = bcf_hdr_id2type(hdr, BCF_HL_INFO, id);
    std::vector<double> values;
    if (type == BCF_HT_INT) {
        int32_t* data = NULL;
        int ndata = 0;
        int n = bcf_get_info_int32(hdr, record, key, &data, &ndata);
        for (int i = 0; i < n && data[i] != bcf_int32_vector_end; i++) values.push_back(data[i] == bcf_int32_missing ? NAN_VALUE : data[i]);
        free(data);
    } else if (type == BCF_HT_REAL) {
        float* data = NULL;
        int ndata = 0;
        int n = bcf_get_info_float(hdr, record, key, &data, &ndata);
        for (int i = 0; i < n && !bcf_float_is_vector_end(data[i]); i++) values.push_back(bcf_float_is_missing(data[i]) ? NAN_VALUE : data[i]);
        free(data);
    }
    return values;
}

double get_info_number(bcf_hdr_t* hdr, bcf1_t* record, const char* key, double default_value) {
    std::vector<double> values = get_info_numbers(hdr, record, key);
    return values.empty() ? default_value : values[0];
}

std::string get_info_string(bcf_hdr_t* hdr, bcf1_t* record, const char* key, const std::string& default_value = "") {
    char* data = NULL;
    int ndata = 0;
    int n = bcf_get_info_string(hdr, record, key, &data, &ndata);
    std::string value = n > 0 && data != NULL ? data : default_value;
    free(data);
    return value;
}

std::string get_format_string(bcf_hdr_t* hdr, bcf1_t* record, const char* key, const std::string& default_value = "") {
    char** data = NULL;
    int ndata = 0;
    int n = bcf_get_format_string(hdr, record, key, &data, &ndata);
    std::string value = n > 0 && data != NULL && data[0] != NULL ? data[0] : default_value;
    if (data != NULL) free(data[0]);
    free(data);
    return value;
}

std::vector<std::string> get_info_strings(bcf_hdr_t* hdr, bcf1_t* record, const char* key) {
    if (!has_info(hdr, record, key)) return {};
    return split(get_info_string(hdr, record, key), ',');
}

std::string normalize_sv_id(const std::string& id) {
    return id.size() >= 4 && id.substr(id.size()-4) == "_DUP" ? id.substr(0, id.size()-4) : id;
}

std::vector<std::string> get_oar_vids(bcf_hdr_t* hdr, bcf1_t* record, const char* key) {
    std::vector<std::string> vids;
    if (!has_format(hdr, record, key)) return vids;
    for (const std::string& value : split(get_format_string(hdr, record, key), ',')) if (!value.empty() && value != ".") vids.push_back(normalize_sv_id(value));
    return vids;
}

std::string get_svtype(bcf_hdr_t* hdr, bcf1_t* record) {
    return get_info_string(hdr, record, "SVTYPE");
}

int64_t record_pos(bcf1_t* record) { return record->pos+1; }
int64_t record_stop(bcf1_t* record) { return record->pos+record->rlen; }

std::string get_svinsseq(bcf_hdr_t* hdr, bcf1_t* record) {
    bcf_unpack(record, BCF_UN_STR);
    std::string alt = record->n_allele > 1 ? record->d.allele[1] : "";
    if (alt.find('<') == std::string::npos) return alt.empty() ? "" : alt.substr(1);
    if (has_info(hdr, record, "SVINSSEQ")) {
        std::string svinsseq = get_info_string(hdr, record, "SVINSSEQ");
        size_t comma = svinsseq.find(',');
        return comma == std::string::npos ? svinsseq : svinsseq.substr(0, comma);
    }
    if (has_info(hdr, record, "LEFT_SVINSSEQ") || has_info(hdr, record, "RIGHT_SVINSSEQ")) {
        std::string left = get_info_string(hdr, record, "LEFT_SVINSSEQ"), right = get_info_string(hdr, record, "RIGHT_SVINSSEQ");
        size_t left_comma = left.find(','), right_comma = right.find(',');
        if (left_comma != std::string::npos) left.resize(left_comma);
        if (right_comma != std::string::npos) right.resize(right_comma);
        return left+"-"+right;
    }
    return "";
}

std::string get_indel_repeat_unit(bcf_hdr_t* hdr, bcf1_t* record) {
    bcf_unpack(record, BCF_UN_STR);
    if (record->n_allele < 2) return "";
    const char* ref = record->d.allele[0], *alt = record->d.allele[1];
    std::string sequence;
    if (alt[0] == '<') {
        if (get_svtype(hdr, record) != "INS" || !has_info(hdr, record, "SVINSSEQ")) return "";
        sequence = get_svinsseq(hdr, record);
        if (sequence == ".") return "";
    } else {
        if (strpbrk(alt, "[]*.") != NULL) return "";
        size_t ref_len = strlen(ref), alt_len = strlen(alt);
        if (ref_len == alt_len) return "";
        sequence = (ref_len > alt_len ? ref : alt)+1;
    }

    // A repeat unit must tile the entire event sequence.
    for (size_t period = 1; period <= sequence.size()/2; period++) {
        if (sequence.size()%period == 0 && std::equal(sequence.begin()+period, sequence.end(), sequence.begin())) return sequence.substr(0, period);
    }
    return sequence;
}

int64_t get_main_svlen(bcf_hdr_t* hdr, bcf1_t* record) {
    std::string svtype = get_svtype(hdr, record);
    std::string svinsseq = get_svinsseq(hdr, record);
    int64_t svlen;
    if (svtype == "INS" || svtype == "INS_TO_DUP" || svtype == "DEL") svlen = int64_t(svinsseq.size())-(record_stop(record)-record_pos(record));
    else if (svtype == "DUP") svlen = record_stop(record)-record_pos(record)+int64_t(svinsseq.size());
    else throw std::runtime_error("Unexpected SVTYPE " + svtype + ".");
    return svlen;
}

int64_t get_svlen(bcf_hdr_t* hdr, bcf1_t* record) {
    int64_t svlen = get_main_svlen(hdr, record);
    for (const std::string& indel : get_info_strings(hdr, record, "AUX_INDELS")) {
        std::vector<std::string> fields = split(indel, ':');
        if (fields.size() < 3) throw std::runtime_error("Malformed AUX_INDELS value " + indel + ".");
        svlen -= std::stoll(fields[1])-std::stoll(fields[0]), svlen += fields[2].size();
    }
    return svlen;
}

int64_t get_edit_distance(bcf_hdr_t* hdr, bcf1_t* record, int64_t svinslen) {
    int64_t edit_distance = record_stop(record)-record_pos(record)+svinslen;
    edit_distance += get_info_strings(hdr, record, "AUX_SNPS").size();
    for (const std::string& indel : get_info_strings(hdr, record, "AUX_INDELS")) {
        std::vector<std::string> fields = split(indel, ':');
        if (fields.size() < 3) throw std::runtime_error("Malformed AUX_INDELS value " + indel + ".");
        edit_distance += std::stoll(fields[1])-std::stoll(fields[0])+fields[2].size();
    }
    return edit_distance;
}

bool gt_as_homopolymer(bcf_hdr_t* hdr, bcf1_t* record) { return has_info(hdr, record, "HP_GENOTYPED"); }
bool has_assembly_evidence(bcf_hdr_t* hdr, bcf1_t* record) { return has_format(hdr, record, "AL") || has_format(hdr, record, "AL2"); }
bool has_extension_evidence(bcf_hdr_t* hdr, bcf1_t* record) { return has_format(hdr, record, "XAL") || has_format(hdr, record, "XAL2"); }

std::string get_model_name(bcf_hdr_t* hdr, bcf1_t* record, int max_is, int read_len) {
    if (USE_HP_SPECIFIC_PATH && gt_as_homopolymer(hdr, record)) return "HP";
    std::string svtype = get_svtype(hdr, record);
    if (svtype == "DUP" && has_info(hdr, record, "INS_TO_DUP")) {
        svtype = "INS_TO_DUP";
        if (get_svlen(hdr, record) > read_len-30) svtype += "_LARGE";
    }
    if (svtype == "DEL") {
        if (std::abs(get_svlen(hdr, record)) >= max_is) svtype += "_LARGE";
        if (!has_format(hdr, record, "XAL")) svtype += "_NOEXL";
    } else if (svtype == "DUP" && get_svlen(hdr, record) > read_len-30) {
        svtype += "_LARGE";
        if (!has_format(hdr, record, "XAL")) svtype += "_NOEXL";
    }
    return svtype;
}

double piecewise_normalise(double value, double minv, double maxv, double quantisation = 0.025) {
    bool neg = value < 0;
    value = std::abs(value);
    double ret_val;
    if (value <= minv) ret_val = value/std::max(1.0, minv)*0.25;
    else if (value > maxv) ret_val = value/std::max(1.0, maxv)*0.25+0.75;
    else ret_val = 0.25+(value-minv)/(maxv-minv)*0.75;
    if (neg) ret_val = -ret_val;
    return std::nearbyint(ret_val/quantisation)*quantisation;
}

double alt_read_fraction(double ar, double rr) {
    return ar/std::max(1.0, ar+rr);
}

std::pair<double, double> normalise_mate_coverage_spans(const std::vector<double>& spans, double reads, double read_len, double quantisation = 0.025) {
    double left = spans[0]/std::max(1.0, reads*read_len), right = spans[1]/std::max(1.0, reads*read_len);
    return {std::nearbyint(left/quantisation)*quantisation, std::nearbyint(right/quantisation)*quantisation};
}

double calculate_z_score(double mean1, double stddev1, double n1, double mean2, double stddev2, double n2) {
    if (std::isnan(mean1) || std::isnan(mean2) || n1 == 0 || n2 == 0) return NAN_VALUE;
    double std_error = std::sqrt(stddev1*stddev1/n1+stddev2*stddev2/n2);
    if (std_error == 0) std_error = 1;
    return (mean1-mean2)/std_error;
}

double consensus_normalisation_edit_distance(bcf_hdr_t* hdr, bcf1_t* record, const std::string& prefix) {
    std::string local_edit_distance_tag = prefix+"CED2";
    double full_edit_distance = get_edit_distance(hdr, record, get_svinsseq(hdr, record).size());
    bool has_consensus1 = has_format(hdr, record, (prefix+"AAS").c_str()), has_consensus2 = has_format(hdr, record, (prefix+"AAS2").c_str());
    if (!has_consensus1 && !has_consensus2) return full_edit_distance;
    if (!has_format(hdr, record, local_edit_distance_tag.c_str())) return (has_consensus1 ? full_edit_distance : 0)+(has_consensus2 ? full_edit_distance : 0);
    std::vector<double> local_edit_distances = get_format_numbers(hdr, record, local_edit_distance_tag.c_str(), {NAN_VALUE, NAN_VALUE});
    return (has_consensus1 ? (std::isfinite(local_edit_distances[0]) ? local_edit_distances[0] : full_edit_distance) : 0)+(has_consensus2 ? (std::isfinite(local_edit_distances[1]) ? local_edit_distances[1] : full_edit_distance) : 0);
}

double consensus_alt_ref_score_diff_to_len(bcf_hdr_t* hdr, bcf1_t* record, const std::string& prefix) {
    double aas1 = get_format_number(hdr, record, (prefix+"AAS").c_str(), 0), aas2 = get_format_number(hdr, record, (prefix+"AAS2").c_str(), 0);
    double ars1 = get_format_number(hdr, record, (prefix+"ARS").c_str(), 0), ars2 = get_format_number(hdr, record, (prefix+"ARS2").c_str(), 0);
    return (aas1-ars1+aas2-ars2)/std::max(1.0, consensus_normalisation_edit_distance(hdr, record, prefix));
}

void add_consensus_alignment_features(features_t& features, bcf_hdr_t* hdr, bcf1_t* record, const std::string& prefix, int read_len) {
    double al1 = get_format_number(hdr, record, (prefix+"AL").c_str(), NAN_VALUE), al2 = get_format_number(hdr, record, (prefix+"AL2").c_str(), NAN_VALUE);
    double normalised_al1, normalised_al2;
    if (prefix.empty()) {
        std::vector<double> factors = get_format_numbers(hdr, record, "MFAL", {(double)read_len, (double)read_len});
        normalised_al1 = std::isfinite(al1) ? al1/factors[0] : NAN_VALUE;
        normalised_al2 = std::isfinite(al2) ? al2/factors[1] : NAN_VALUE;
    } else {
        double trimmed_al1 = get_format_number(hdr, record, "TAL", NAN_VALUE), trimmed_al2 = get_format_number(hdr, record, "TAL2", NAN_VALUE);
        normalised_al1 = std::isfinite(al1) && std::isfinite(trimmed_al1) ? (al1-trimmed_al1)/(2.0*GENOTYPE_CONSENSUS_EXTENSION) : NAN_VALUE;
        normalised_al2 = std::isfinite(al2) && std::isfinite(trimmed_al2) ? (al2-trimmed_al2)/(2.0*GENOTYPE_CONSENSUS_EXTENSION) : NAN_VALUE;
    }
    features[prefix+"AL1"] = normalised_al1;
    features[prefix+"AL2"] = normalised_al2;
    features[prefix+"AL"] = std::isfinite(normalised_al1) || std::isfinite(normalised_al2) ? (std::isfinite(normalised_al1) ? normalised_al1 : 0)+(std::isfinite(normalised_al2) ? normalised_al2 : 0) : NAN_VALUE;
    double aas1 = get_format_number(hdr, record, (prefix+"AAS").c_str(), 0), aas2 = get_format_number(hdr, record, (prefix+"AAS2").c_str(), 0);
    double ars1 = get_format_number(hdr, record, (prefix+"ARS").c_str(), 0), ars2 = get_format_number(hdr, record, (prefix+"ARS2").c_str(), 0);
    features[prefix+"AAS_"+prefix+"ARS_DIFF_TO_LEN"] = (aas1-ars1+aas2-ars2)/std::max(1.0, consensus_normalisation_edit_distance(hdr, record, prefix));
    if (prefix.empty()) {
        double alt_scores[] = {get_format_number(hdr, record, "AAS", NAN_VALUE), get_format_number(hdr, record, "AAS2", NAN_VALUE)};
        double aux_ref_scores[] = {get_format_number(hdr, record, "AUXRS", NAN_VALUE), get_format_number(hdr, record, "AUXRS2", NAN_VALUE)};
        double score_diff = 0;
        int n_valid = 0;
        for (int i = 0; i < 2; i++) {
            if (!std::isfinite(alt_scores[i]) || !std::isfinite(aux_ref_scores[i])) continue;
            score_diff += alt_scores[i]-aux_ref_scores[i];
            n_valid++;
        }
        features["AAS_AUXRS_DIFF_TO_LEN"] = n_valid > 0 ? score_diff/std::max(1.0, n_valid*double(std::abs(get_main_svlen(hdr, record)))) : NAN_VALUE;
        double expected_gains[] = {get_format_number(hdr, record, "EAG", NAN_VALUE), get_format_number(hdr, record, "EAG2", NAN_VALUE)};
        features["EAG"] = expected_gains[0]; features["EAG2"] = expected_gains[1];
        double observed_gain = 0, expected_gain = 0;
        // Pair scores and EAG from the same breakpoint/targets. Missing EAG also encodes incomplete main-edit coverage.
        // Require every present consensus to be usable; sum gains before dividing, without clamping the ratio.
        for (int i = 0; i < 2; i++) {
            double length = i == 0 ? al1 : al2;
            if (!std::isfinite(alt_scores[i]) && !std::isfinite(aux_ref_scores[i]) && !std::isfinite(expected_gains[i]) && !std::isfinite(length)) continue;
            if (!std::isfinite(alt_scores[i]) || !std::isfinite(aux_ref_scores[i]) || !std::isfinite(expected_gains[i]) || expected_gains[i] <= 0) {
                observed_gain = NAN_VALUE;
                break;
            }
            observed_gain += alt_scores[i]-aux_ref_scores[i];
            expected_gain += expected_gains[i];
        }
        features["AAS_AUXRS_DIFF_TO_EAG"] = expected_gain > 0 ? observed_gain/expected_gain : NAN_VALUE;
        double imaux[] = {get_format_number(hdr, record, "IMAUX", NAN_VALUE), get_format_number(hdr, record, "IMAUX2", NAN_VALUE)};
        double lengths[] = {al1, al2};
        double corrected_score = 0, total_length = 0;
        for (int i = 0; i < 2; i++) {
            if (!std::isfinite(alt_scores[i]) && !std::isfinite(lengths[i])) continue;
            if (!std::isfinite(alt_scores[i]) || !std::isfinite(imaux[i]) || !std::isfinite(lengths[i]) || lengths[i] <= 0) {
                corrected_score = NAN_VALUE;
                break;
            }
            corrected_score += alt_scores[i]+imaux[i];
            total_length += lengths[i];
        }
        features["AAS_IMAUX_TO_LEN"] = total_length > 0 ? corrected_score/total_length : NAN_VALUE;
        features["AL_MINUS_AAS_IMAUX"] = total_length > 0 ? total_length-corrected_score : NAN_VALUE;
    }
    std::vector<double> ass1 = get_format_numbers(hdr, record, (prefix+"ASS").c_str(), {NAN_VALUE, NAN_VALUE});
    std::vector<double> ass2 = get_format_numbers(hdr, record, (prefix+"ASS2").c_str(), {NAN_VALUE, NAN_VALUE});
    features[prefix+"ASS1_LEFT_RATIO"] = ass1[0]/std::max(1.0, al1); features[prefix+"ASS1_RIGHT_RATIO"] = ass1[1]/std::max(1.0, al1);
    features[prefix+"ASS2_LEFT_RATIO"] = ass2[0]/std::max(1.0, al2); features[prefix+"ASS2_RIGHT_RATIO"] = ass2[1]/std::max(1.0, al2);
    std::vector<double> assc1 = get_format_numbers(hdr, record, (prefix+"ASSC").c_str(), {NAN_VALUE, NAN_VALUE});
    std::vector<double> assc2 = get_format_numbers(hdr, record, (prefix+"ASSC2").c_str(), {NAN_VALUE, NAN_VALUE});
    std::vector<double> asscia1 = get_format_numbers(hdr, record, (prefix+"ASSCIA").c_str(), {NAN_VALUE, NAN_VALUE});
    std::vector<double> asscia2 = get_format_numbers(hdr, record, (prefix+"ASSC2IA").c_str(), {NAN_VALUE, NAN_VALUE});
    features[prefix+"ASSC1_IA_RATIO"] = (assc1[0]+assc1[1])/std::max(1.0, asscia1[0]+asscia1[1]);
    features[prefix+"ASSC2_IA_RATIO"] = (assc2[0]+assc2[1])/std::max(1.0, asscia2[0]+asscia2[1]);
    features[prefix+"ASSC1_IA_DIFF"] = (asscia1[0]+asscia1[1]-assc1[0]-assc1[1])/std::max(1.0, ass1[0]+ass1[1]);
    features[prefix+"ASSC2_IA_DIFF"] = (asscia2[0]+asscia2[1]-assc2[0]-assc2[1])/std::max(1.0, ass2[0]+ass2[1]);
}

uint64_t fnv1a(const std::string& value) {
    uint64_t hash = 14695981039346656037ULL;
    for (unsigned char c : value) hash = (hash^c)*1099511628211ULL;
    return hash;
}

uint64_t generate_id(bcf_hdr_t* hdr, bcf1_t* record, const std::string& model_name) {
    std::ostringstream key;
    key << bcf_seqname(hdr, record) << ':' << record_pos(record) << '-' << record_stop(record) << ':' << get_svtype(hdr, record) << ':' << get_svlen(hdr, record) << ':' << get_svinsseq(hdr, record) << ':' << get_info_string(hdr, record, "AUX_SNPS") << ':' << get_info_string(hdr, record, "AUX_INDELS") << ':' << (record->d.id == NULL ? "." : record->d.id) << ':' << model_name;
    return fnv1a(key.str());
}

selected_alt_read_metrics_t select_alt_read_metrics_for_oar_vids(bcf_hdr_t* hdr, bcf1_t* record, const char* key, int bp_idx, const std::unordered_map<std::string, std::vector<alt_read_metrics_t>>& alt_reads_by_vid) {
    typedef std::pair<const alt_read_metrics_t*, std::string> candidate_t;
    std::vector<candidate_t> candidates;
    for (const std::string& vid : get_oar_vids(hdr, record, key)) {
        auto it = alt_reads_by_vid.find(vid);
        if (it != alt_reads_by_vid.end()) for (const alt_read_metrics_t& values : it->second) candidates.push_back({&values, vid});
    }
    if (candidates.empty()) return {0, 0, 0, 0, 0, 0, 0, 0, 0, NAN_VALUE, NAN_VALUE, nullptr, false, 0, NAN_VALUE, {NAN_VALUE, NAN_VALUE}};
    auto better = [bp_idx](const candidate_t& a, const candidate_t& b) {
        if (a.first->ar(bp_idx) != b.first->ar(bp_idx)) return a.first->ar(bp_idx) > b.first->ar(bp_idx);
        if (a.first->arc(bp_idx) != b.first->arc(bp_idx)) return a.first->arc(bp_idx) > b.first->arc(bp_idx);
        if (a.first->are(bp_idx) != b.first->are(bp_idx)) return a.first->are(bp_idx) > b.first->are(bp_idx);
        return a.second < b.second;
    };
    const alt_read_metrics_t* selected = std::min_element(candidates.begin(), candidates.end(), better)->first;
    double min_ar_over_nar = std::min(selected->ar1/std::max(1.0, selected->ar1+selected->nar1), selected->ar2/std::max(1.0, selected->ar2+selected->nar2));
    double min_arc_over_narc = std::min(selected->ar1c/std::max(1.0, selected->ar1c+selected->nar1c), selected->ar2c/std::max(1.0, selected->ar2c+selected->nar2c));
    double min_are_over_nare = std::min(selected->ar1e/std::max(1.0, selected->ar1e+selected->nar1e), selected->ar2e/std::max(1.0, selected->ar2e+selected->nar2e));
    return {selected->ar(bp_idx), selected->arc(bp_idx), selected->archq(bp_idx), selected->are(bp_idx), (double)selected->hp_genotyped, std::min(selected->ar1chq, selected->ar2chq), min_ar_over_nar, min_arc_over_narc, min_are_over_nare, selected->has_extension_evidence ? selected->xaas_xars_diff_to_len : NAN_VALUE, selected->has_assembly_evidence ? selected->aas_ars_diff_to_len : NAN_VALUE, &selected->repeat_unit, true, selected->start, selected->ar1_over_rr1, selected->ar1cmhqspan};
}

void add_base_count_features(features_t& features, const std::vector<double>& counts, const std::string& prefix, const std::string& max_name) {
    double total = 0;
    for (double count : counts) total += count;
    double denom = std::max(1.0, total);
    features[prefix+"A_RATIO"] = counts[0]/denom;
    features[prefix+"C_RATIO"] = counts[1]/denom;
    features[prefix+"G_RATIO"] = counts[2]/denom;
    features[prefix+"T_RATIO"] = counts[3]/denom;
    features[max_name] = std::max(std::max(features[prefix+"A_RATIO"], features[prefix+"C_RATIO"]), std::max(features[prefix+"G_RATIO"], features[prefix+"T_RATIO"]));
}

void add_read_pair_features(features_t& features, bcf_hdr_t* hdr, bcf1_t* record, const std::string& prefix, double min_disc_pairs, double max_disc_pairs, double& reads, double& nma1, double& nma2, double& nms1, double& nms2) {
    reads = get_format_number(hdr, record, prefix.c_str(), 0);
    std::vector<double> hq = get_format_numbers(hdr, record, (prefix+"HQ").c_str(), {0, 0});
    std::vector<double> nma = get_format_numbers(hdr, record, (prefix+"NMA").c_str(), {NAN_VALUE, NAN_VALUE});
    std::vector<double> nms = get_format_numbers(hdr, record, (prefix+"NMS").c_str(), {NAN_VALUE, NAN_VALUE});
    nma1 = nma[0]; nma2 = nma[1]; nms1 = nms[0]; nms2 = nms[1];
    features[prefix] = piecewise_normalise(reads, min_disc_pairs, max_disc_pairs);
    features[prefix+"HQ_1"] = piecewise_normalise(hq[0], min_disc_pairs, max_disc_pairs);
    features[prefix+"HQ_2"] = piecewise_normalise(hq[1], min_disc_pairs, max_disc_pairs);
    features[prefix+"HQ_1_RATIO"] = hq[0]/std::max(1.0, reads);
    features[prefix+"HQ_2_RATIO"] = hq[1]/std::max(1.0, reads);
    std::vector<double> min_mq = get_format_numbers(hdr, record, (prefix+"mQ").c_str(), {NAN_VALUE, NAN_VALUE});
    std::vector<double> max_mq = get_format_numbers(hdr, record, (prefix+"MQ").c_str(), {NAN_VALUE, NAN_VALUE});
    features[prefix+"mQ_1"] = min_mq[0]; features[prefix+"mQ_2"] = min_mq[1];
    features[prefix+"MQ_1"] = max_mq[0]; features[prefix+"MQ_2"] = max_mq[1];
}

std::pair<double, double> adjacent_hp_strand_features(double side, double alt_forward, double alt_reverse, double ref_forward, double ref_reverse) {
    if (std::isnan(side)) return {NAN_VALUE, NAN_VALUE};
    bool forward_exposed = side == -1;
    double exposed_alt = forward_exposed ? alt_forward : alt_reverse;
    double clean_alt = forward_exposed ? alt_reverse : alt_forward;
    double clean_ref = forward_exposed ? ref_reverse : ref_forward;
    double total_alt = exposed_alt+clean_alt, clean_total = clean_alt+clean_ref;
    return {total_alt == 0 ? NAN_VALUE : exposed_alt/total_alt, clean_total == 0 ? NAN_VALUE : clean_alt/clean_total};
}

void add_hp_dosage_features(features_t& features, bcf_hdr_t* hdr, bcf1_t* record) {
    float hp[3] = {NAN, NAN, NAN};
    const bcf_fmt_t* field = bcf_get_fmt(hdr, record, "SVHPF");
    if (field) {
        if (field->type != BCF_BT_CHAR || field->n < 1 || field->n > 64)
            throw std::runtime_error("Invalid FORMAT/SVHPF type or size.");
        // HTSlib can include the trailing NUL in the field length.
        const int length = field->n - (field->p[field->n - 1] == 0);
        std::string text(reinterpret_cast<const char*>(field->p), length);
        if (text != ".") {
            if (text.find_first_not_of("0123456789.+-eE|") != std::string::npos)
                throw std::runtime_error("Invalid FORMAT/SVHPF value.");
            const char* cur = text.c_str();
            for (int j = 0; j < 3; ++j) {
                char* end = nullptr;
                hp[j] = std::strtof(cur, &end);
                if (end == cur || !std::isfinite(hp[j]) || (j < 2 ? *end != '|' : *end != '\0'))
                    throw std::runtime_error("Invalid FORMAT/SVHPF triple.");
                if (j < 2) cur = end + 1;
            }
            // The writer requires ten raw reads, each contributing at least half a fragment.
            if (hp[0] < 0 || hp[0] > 1 || hp[2] < 5)
                throw std::runtime_error("Out-of-range FORMAT/SVHPF.");
        }
    }
    features["HP_HOM_POSTERIOR"] = hp[0];
    features["HP_HOM_LOGLIK_DIFF"] = hp[1];
    features["HP_EFFECTIVE_DEPTH"] = hp[2];
}

std::vector<double> record_to_features(bcf_hdr_t* hdr, bcf1_t* record, const stats_t& stats, const std::vector<std::string>& feature_names, const std::unordered_map<std::string, std::vector<alt_read_metrics_t>>& alt_reads_by_vid) {
    std::string chrom = bcf_seqname(hdr, record);
    double min_depth = get_stat(stats, "min_depth", chrom), max_depth = get_stat(stats, "max_depth", chrom);
    int max_is = get_stat(stats, "max_is", "."), read_len = get_stat(stats, "read_len", ".");
    double min_pairs_crossing_point = stats.at("min_pairs_crossing_gap").at("0"), max_pairs_crossing_point = stats.at("max_pairs_crossing_gap").at("0");
    std::string model_name = get_model_name(hdr, record, max_is, read_len), svtype = get_svtype(hdr, record), source = get_info_string(hdr, record, "SOURCE");
    features_t features;
    features["START_STOP_DIST"] = record_stop(record)-record_pos(record);
    int64_t signed_svlen = get_svlen(hdr, record);
    double svlen = std::abs(signed_svlen);
    features["SVLEN"] = std::log1p(svlen);
    std::string svinsseq = get_svinsseq(hdr, record);
    int64_t svinslen = svinsseq.size(), edit_distance = get_edit_distance(hdr, record, svinslen);
    features["SVINSLEN"] = svinslen; features["EDIT_DISTANCE"] = edit_distance;
    features["INS_SEQ_COV_PREFIX_LEN"] = 1; features["INS_SEQ_COV_SUFFIX_LEN"] = 1;
    size_t dash = svinsseq.find('-');
    if (dash != std::string::npos && !svinsseq.empty()) {
        features["INS_SEQ_COV_PREFIX_LEN"] = (double)dash/svinsseq.size();
        features["INS_SEQ_COV_SUFFIX_LEN"] = (double)(svinsseq.size()-dash-1)/svinsseq.size();
    }
    std::vector<double> earf = get_format_numbers(hdr, record, "EARF", {NAN_VALUE, NAN_VALUE});
    double exp_alt_reads_freq1 = earf[0], exp_alt_reads_freq2 = earf[1];
    features["EXP_ALT_READS_FREQ1"] = std::nearbyint(exp_alt_reads_freq1*100)/100;
    features["EXP_ALT_READS_FREQ2"] = std::nearbyint(exp_alt_reads_freq2*100)/100;
    for (const char* key : {"REF1_HP_LEN", "REF2_HP_LEN", "ALT1_HP_LEN", "ALT2_HP_LEN"}) features[key] = get_info_number(hdr, record, key, NAN_VALUE);

    add_base_count_features(features, get_info_numbers(hdr, record, "LEFT_ANCHOR_BASE_COUNT"), "LEFT_ANCHOR_", "MAX_LEFT_ANCHOR_BASE_RATIO");
    add_base_count_features(features, get_info_numbers(hdr, record, "LEFT_FLANKING_BASE_COUNT_50"), "LEFT_FLANKING_", "MAX_LEFT_FLANKING_BASE_RATIO_50");
    features["LEFT_FLANKING_A_RATIO_50"] = features["LEFT_FLANKING_A_RATIO"]; features["LEFT_FLANKING_C_RATIO_50"] = features["LEFT_FLANKING_C_RATIO"]; features["LEFT_FLANKING_G_RATIO_50"] = features["LEFT_FLANKING_G_RATIO"]; features["LEFT_FLANKING_T_RATIO_50"] = features["LEFT_FLANKING_T_RATIO"];
    add_base_count_features(features, get_info_numbers(hdr, record, "LEFT_FLANKING_BASE_COUNT_100"), "LEFT_FLANKING_100_", "MAX_LEFT_FLANKING_BASE_RATIO_100");
    features["LEFT_FLANKING_A_RATIO_100"] = features["LEFT_FLANKING_100_A_RATIO"]; features["LEFT_FLANKING_C_RATIO_100"] = features["LEFT_FLANKING_100_C_RATIO"]; features["LEFT_FLANKING_G_RATIO_100"] = features["LEFT_FLANKING_100_G_RATIO"]; features["LEFT_FLANKING_T_RATIO_100"] = features["LEFT_FLANKING_100_T_RATIO"];
    add_base_count_features(features, get_info_numbers(hdr, record, "LEFT_FLANKING_BASE_COUNT_500"), "LEFT_FLANKING_500_", "MAX_LEFT_FLANKING_BASE_RATIO_500");
    features["LEFT_FLANKING_A_RATIO_500"] = features["LEFT_FLANKING_500_A_RATIO"]; features["LEFT_FLANKING_C_RATIO_500"] = features["LEFT_FLANKING_500_C_RATIO"]; features["LEFT_FLANKING_G_RATIO_500"] = features["LEFT_FLANKING_500_G_RATIO"]; features["LEFT_FLANKING_T_RATIO_500"] = features["LEFT_FLANKING_500_T_RATIO"];
    add_base_count_features(features, get_info_numbers(hdr, record, "RIGHT_ANCHOR_BASE_COUNT"), "RIGHT_ANCHOR_", "MAX_RIGHT_ANCHOR_BASE_RATIO");
    add_base_count_features(features, get_info_numbers(hdr, record, "RIGHT_FLANKING_BASE_COUNT_50"), "RIGHT_FLANKING_", "MAX_RIGHT_FLANKING_BASE_RATIO_50");
    features["RIGHT_FLANKING_A_RATIO_50"] = features["RIGHT_FLANKING_A_RATIO"]; features["RIGHT_FLANKING_C_RATIO_50"] = features["RIGHT_FLANKING_C_RATIO"]; features["RIGHT_FLANKING_G_RATIO_50"] = features["RIGHT_FLANKING_G_RATIO"]; features["RIGHT_FLANKING_T_RATIO_50"] = features["RIGHT_FLANKING_T_RATIO"];
    add_base_count_features(features, get_info_numbers(hdr, record, "RIGHT_FLANKING_BASE_COUNT_100"), "RIGHT_FLANKING_100_", "MAX_RIGHT_FLANKING_BASE_RATIO_100");
    features["RIGHT_FLANKING_A_RATIO_100"] = features["RIGHT_FLANKING_100_A_RATIO"]; features["RIGHT_FLANKING_C_RATIO_100"] = features["RIGHT_FLANKING_100_C_RATIO"]; features["RIGHT_FLANKING_G_RATIO_100"] = features["RIGHT_FLANKING_100_G_RATIO"]; features["RIGHT_FLANKING_T_RATIO_100"] = features["RIGHT_FLANKING_100_T_RATIO"];
    add_base_count_features(features, get_info_numbers(hdr, record, "RIGHT_FLANKING_BASE_COUNT_500"), "RIGHT_FLANKING_500_", "MAX_RIGHT_FLANKING_BASE_RATIO_500");
    features["RIGHT_FLANKING_A_RATIO_500"] = features["RIGHT_FLANKING_500_A_RATIO"]; features["RIGHT_FLANKING_C_RATIO_500"] = features["RIGHT_FLANKING_500_C_RATIO"]; features["RIGHT_FLANKING_G_RATIO_500"] = features["RIGHT_FLANKING_500_G_RATIO"]; features["RIGHT_FLANKING_T_RATIO_500"] = features["RIGHT_FLANKING_500_T_RATIO"];
    add_base_count_features(features, get_info_numbers(hdr, record, "SV_REF_PREFIX_BASE_COUNT"), "SV_REF_PREFIX_", "MAX_SV_REF_PREFIX_BASE_RATIO");
    add_base_count_features(features, get_info_numbers(hdr, record, "SV_REF_SUFFIX_BASE_COUNT"), "SV_REF_SUFFIX_", "MAX_SV_REF_SUFFIX_BASE_RATIO");
    add_base_count_features(features, get_info_numbers(hdr, record, "INS_PREFIX_BASE_COUNT"), "INS_PREFIX_", "MAX_INS_PREFIX_BASE_COUNT_RATIO");
    add_base_count_features(features, get_info_numbers(hdr, record, "INS_SUFFIX_BASE_COUNT"), "INS_SUFFIX_", "MAX_INS_SUFFIX_BASE_COUNT_RATIO");
    features["TD"] = get_format_number(hdr, record, "TD", 0);

    // Use raw FORMAT counts from each breakpoint and propagate missing operands as NaN.
    bool too_deep = features["TD"] == 1;
    for (int bp = 1; bp <= 2; bp++) {
        std::string n = std::to_string(bp), oar_tag = "OAR"+n;
        double raw_ar = get_format_number(hdr, record, ("AR"+n).c_str(), NAN_VALUE);
        double raw_rr = get_format_number(hdr, record, ("RR"+n).c_str(), NAN_VALUE);
        double raw_oar = get_format_number(hdr, record, oar_tag.c_str(), NAN_VALUE);
        double raw_orr = get_format_number(hdr, record, ("ORR"+n).c_str(), NAN_VALUE);
        double same_edit = get_format_number(hdr, record, (oar_tag+"OVLID").c_str(), NAN_VALUE);
        double overlap = get_format_number(hdr, record, (oar_tag+"OVL").c_str(), NAN_VALUE);
        double total = raw_ar+raw_rr+raw_oar-raw_orr;
        features["SAME_EDIT_FRAC"+n] = too_deep || total == 0 ? NAN_VALUE : (raw_ar+same_edit)/total;
        features[oar_tag+"OVL_FRAC"] = too_deep || raw_oar == 0 ? NAN_VALUE : overlap/raw_oar;
    }

    double alt_factor = get_format_number(hdr, record, "HPAF", 1.0), ref_factor = get_format_number(hdr, record, "HPRF", 1.0);
    double ar1 = get_count_number(hdr, record, "AR1", alt_factor, 0), ar1c = get_count_number(hdr, record, "AR1C", alt_factor, 0), ar1chq = get_count_number(hdr, record, "AR1CHQ", alt_factor, 0);
    double ar1ce = get_count_number(hdr, record, "AR1CE", alt_factor, 0), ar1cehq = get_count_number(hdr, record, "AR1CEHQ", alt_factor, 0), ar1e = get_count_number(hdr, record, "AR1E", alt_factor, 0), ar1ehq = get_count_number(hdr, record, "AR1EHQ", alt_factor, 0);
    double ar1cas = get_format_number(hdr, record, "AR1CAS", NAN_VALUE), ar1css = get_format_number(hdr, record, "AR1CSS", NAN_VALUE);
    double ar1_adj = exp_alt_reads_freq1 > 0 ? ar1/exp_alt_reads_freq1 : ar1, ar1c_adj = exp_alt_reads_freq1 > 0 ? ar1c/exp_alt_reads_freq1 : ar1c;
    features["AR1"] = piecewise_normalise(ar1, min_depth, max_depth); features["AR1C"] = piecewise_normalise(ar1c, min_depth, max_depth);
    features["AR1_ADJ"] = piecewise_normalise(ar1_adj, min_depth, max_depth); features["AR1C_ADJ"] = piecewise_normalise(ar1c_adj, min_depth, max_depth);
    features["AR1C_RATIO"] = ar1c/std::max(1.0, ar1); features["AR1CmQ"] = get_format_number(hdr, record, "AR1CmQ", NAN_VALUE); features["AR1CMQ"] = get_format_number(hdr, record, "AR1CMQ", NAN_VALUE);
    features["AR1CHQ"] = piecewise_normalise(ar1chq, min_depth, max_depth); features["AR1C_HQ_RATIO"] = ar1chq/std::max(1.0, ar1c);
    features["AR1E"] = piecewise_normalise(ar1e, min_depth, max_depth); features["AR1EmQ"] = get_format_number(hdr, record, "AR1EmQ", NAN_VALUE); features["AR1EMQ"] = get_format_number(hdr, record, "AR1EMQ", NAN_VALUE);
    features["AR1E_HQ_RATIO"] = ar1ehq/std::max(1.0, ar1e); features["AR1E_RATIO"] = ar1e/std::max(1.0, ar1);
    features["AR1CE"] = piecewise_normalise(ar1ce, min_depth, max_depth); features["AR1CEmQ"] = get_format_number(hdr, record, "AR1CEmQ", NAN_VALUE); features["AR1CEMQ"] = get_format_number(hdr, record, "AR1CEMQ", NAN_VALUE);
    features["AR1CE_HQ_RATIO"] = ar1cehq/std::max(1.0, ar1ce); features["AR1CE_RATIO"] = ar1ce/std::max(1.0, ar1c);
    std::pair<double, double> spans = normalise_mate_coverage_spans(get_count_numbers(hdr, record, "AR1CMSPAN", alt_factor, {0, 0}), ar1c, read_len);
    features["AR1CMSPAN_1"] = spans.first; features["AR1CMSPAN_2"] = spans.second;
    spans = normalise_mate_coverage_spans(get_count_numbers(hdr, record, "AR1CMHQSPAN", alt_factor, {0, 0}), ar1chq, read_len);
    features["AR1CMHQSPAN_1"] = spans.first; features["AR1CMHQSPAN_2"] = spans.second;
    features["AR1HPMODE"] = get_format_number(hdr, record, "AR1HPMODE", NAN_VALUE); features["AR1CHPMODE"] = get_format_number(hdr, record, "AR1CHPMODE", NAN_VALUE);
    features["AR1HPMODE_AR1CHPMODE_DIFF"] = features["AR1HPMODE"]-features["AR1CHPMODE"];
    features["AR1HPMODE_ALTLEN_DIFF"] = features["AR1HPMODE"]-features["ALT1_HP_LEN"]; features["AR1CHPMODE_ALTLEN_DIFF"] = features["AR1CHPMODE"]-features["ALT1_HP_LEN"];
    for (const char* key : {"AR1CHPIQR", "AR1CHPmQ", "AR1CHPMQ", "AR1CHPAQ", "AR1CHPSQ", "AR1HP5PMR", "AR1HP3PMR"}) features[key] = get_format_number(hdr, record, key, NAN_VALUE);

    bool has_ar2 = has_format(hdr, record, "AR2");
    double ar2 = get_count_number(hdr, record, "AR2", alt_factor, 0), ar2c = get_count_number(hdr, record, "AR2C", alt_factor, 0), ar2chq = get_count_number(hdr, record, "AR2CHQ", alt_factor, 0);
    double ar2ce = get_count_number(hdr, record, "AR2CE", alt_factor, 0), ar2cehq = get_count_number(hdr, record, "AR2CEHQ", alt_factor, 0), ar2e = get_count_number(hdr, record, "AR2E", alt_factor, 0), ar2ehq = get_count_number(hdr, record, "AR2EHQ", alt_factor, 0);
    double ar2cas = get_format_number(hdr, record, "AR2CAS", NAN_VALUE), ar2css = get_format_number(hdr, record, "AR2CSS", NAN_VALUE);
    if (!has_ar2) ar2 = ar1, ar2c = ar1c, ar2chq = ar1chq, ar2ce = ar1ce, ar2cehq = ar1cehq, ar2e = ar1e, ar2ehq = ar1ehq, ar2cas = ar1cas, ar2css = ar1css;
    double ar2_adj = has_ar2 && exp_alt_reads_freq2 > 0 ? ar2/exp_alt_reads_freq2 : (has_ar2 ? ar2 : ar1_adj), ar2c_adj = has_ar2 && exp_alt_reads_freq2 > 0 ? ar2c/exp_alt_reads_freq2 : (has_ar2 ? ar2c : ar1c_adj);
    features["AR2"] = piecewise_normalise(ar2, min_depth, max_depth); features["AR2C"] = piecewise_normalise(ar2c, min_depth, max_depth);
    features["AR2_ADJ"] = piecewise_normalise(ar2_adj, min_depth, max_depth); features["AR2C_ADJ"] = piecewise_normalise(ar2c_adj, min_depth, max_depth);
    features["AR2C_RATIO"] = ar2c/std::max(1.0, ar2); features["AR2CmQ"] = has_ar2 ? get_format_number(hdr, record, "AR2CmQ", NAN_VALUE) : features["AR1CmQ"]; features["AR2CMQ"] = has_ar2 ? get_format_number(hdr, record, "AR2CMQ", NAN_VALUE) : features["AR1CMQ"];
    features["AR2CHQ"] = piecewise_normalise(ar2chq, min_depth, max_depth); features["AR2C_HQ_RATIO"] = ar2chq/std::max(1.0, ar2c);
    features["AR2E"] = piecewise_normalise(ar2e, min_depth, max_depth); features["AR2EmQ"] = has_ar2 ? get_format_number(hdr, record, "AR2EmQ", NAN_VALUE) : features["AR1EmQ"]; features["AR2EMQ"] = has_ar2 ? get_format_number(hdr, record, "AR2EMQ", NAN_VALUE) : features["AR1EMQ"];
    features["AR2E_HQ_RATIO"] = ar2ehq/std::max(1.0, ar2e); features["AR2E_RATIO"] = ar2e/std::max(1.0, ar2);
    features["AR2CE"] = piecewise_normalise(ar2ce, min_depth, max_depth); features["AR2CEmQ"] = has_ar2 ? get_format_number(hdr, record, "AR2CEmQ", NAN_VALUE) : features["AR1CEmQ"]; features["AR2CEMQ"] = has_ar2 ? get_format_number(hdr, record, "AR2CEMQ", NAN_VALUE) : features["AR1CEMQ"];
    features["AR2CE_HQ_RATIO"] = ar2cehq/std::max(1.0, ar2ce); features["AR2CE_RATIO"] = ar2ce/std::max(1.0, ar2c);
    spans = has_ar2 ? normalise_mate_coverage_spans(get_count_numbers(hdr, record, "AR2CMSPAN", alt_factor, {0, 0}), ar2c, read_len) : std::make_pair(features["AR1CMSPAN_1"], features["AR1CMSPAN_2"]);
    features["AR2CMSPAN_1"] = spans.first; features["AR2CMSPAN_2"] = spans.second;
    spans = has_ar2 ? normalise_mate_coverage_spans(get_count_numbers(hdr, record, "AR2CMHQSPAN", alt_factor, {0, 0}), ar2chq, read_len) : std::make_pair(features["AR1CMHQSPAN_1"], features["AR1CMHQSPAN_2"]);
    features["AR2CMHQSPAN_1"] = spans.first; features["AR2CMHQSPAN_2"] = spans.second;

    double ar1cf_count = get_count_number(hdr, record, "AR1CF", alt_factor, 0), ar1cr_count = get_count_number(hdr, record, "AR1CR", alt_factor, 0), ar2cf_count = get_count_number(hdr, record, "AR2CF", alt_factor, 0), ar2cr_count = get_count_number(hdr, record, "AR2CR", alt_factor, 0);
    double ar1cf = ar1cf_count/std::max(1.0, ar1c), ar1cr = ar1cr_count/std::max(1.0, ar1c), ar2cf = has_ar2 ? ar2cf_count/std::max(1.0, ar2c) : ar1cf, ar2cr = has_ar2 ? ar2cr_count/std::max(1.0, ar2c) : ar1cr;
    features["ARCF"] = ar1cf+ar2cf; features["ARCR"] = ar1cr+ar2cr; features["MAXARCD"] = std::max(features["ARCF"], features["ARCR"]);
    double ar1cef = get_count_number(hdr, record, "AR1CEF", alt_factor, 0, std::max(1.0, ar1ce)), ar1cer = get_count_number(hdr, record, "AR1CER", alt_factor, 0, std::max(1.0, ar1ce));
    double ar2cef = has_ar2 ? get_count_number(hdr, record, "AR2CEF", alt_factor, 0, std::max(1.0, ar2ce)) : ar1cef, ar2cer = has_ar2 ? get_count_number(hdr, record, "AR2CER", alt_factor, 0, std::max(1.0, ar2ce)) : ar1cer;
    features["ARCEF"] = ar1cef+ar2cef; features["ARCER"] = ar1cer+ar2cer; features["MAXARCED"] = std::max(features["ARCEF"], features["ARCER"]);
    double ar1ef = get_count_number(hdr, record, "AR1EF", alt_factor, 0, std::max(1.0, ar1e)), ar1er = get_count_number(hdr, record, "AR1ER", alt_factor, 0, std::max(1.0, ar1e));
    double ar2ef = has_ar2 ? get_count_number(hdr, record, "AR2EF", alt_factor, 0, std::max(1.0, ar2e)) : ar1ef, ar2er = has_ar2 ? get_count_number(hdr, record, "AR2ER", alt_factor, 0, std::max(1.0, ar2e)) : ar1er;
    features["AREF"] = ar1ef+ar2ef; features["ARER"] = ar1er+ar2er; features["MAXARED"] = std::max(features["AREF"], features["ARER"]);

    selected_alt_read_metrics_t other1 = select_alt_read_metrics_for_oar_vids(hdr, record, "OAR1VID", 0, alt_reads_by_vid), other2 = select_alt_read_metrics_for_oar_vids(hdr, record, "OAR2VID", 1, alt_reads_by_vid);
    features["OTHER1_SAME_UNIT"] = NAN_VALUE;
    if (other1.found && !other1.repeat_unit->empty()) {
        std::string repeat_unit = get_indel_repeat_unit(hdr, record);
        if (!repeat_unit.empty()) features["OTHER1_SAME_UNIT"] = repeat_unit.size() == other1.repeat_unit->size() && (repeat_unit+repeat_unit).find(*other1.repeat_unit) != std::string::npos;
    }
    // OAR C/CHQ/E classify the target's shared reads relative to their assigned donors.
    double oar1 = get_format_number(hdr, record, "OAR1", 0), oar1c = get_format_number(hdr, record, "OAR1C", 0), oar1chq = get_format_number(hdr, record, "OAR1CHQ", 0), oar1e = get_format_number(hdr, record, "OAR1E", 0), oar1max = get_format_number(hdr, record, "OAR1MAX", 0);
    double oar2 = get_format_number(hdr, record, "OAR2", 0), oar2c = get_format_number(hdr, record, "OAR2C", 0), oar2chq = get_format_number(hdr, record, "OAR2CHQ", 0), oar2e = get_format_number(hdr, record, "OAR2E", 0), oar2max = get_format_number(hdr, record, "OAR2MAX", 0);
    if (!has_format(hdr, record, "OAR2")) other2 = other1, oar2 = oar1, oar2c = oar1c, oar2chq = oar1chq, oar2e = oar1e, oar2max = oar1max;
    features["OTHER_HP_GENOTYPED"] = std::max(other1.hp_genotyped, other2.hp_genotyped);
    for (int bp = 1; bp <= 2; bp++) {
        selected_alt_read_metrics_t other = bp == 1 ? other1 : other2;
        double oar = bp == 1 ? oar1 : oar2, oarc = bp == 1 ? oar1c : oar2c, oarchq = bp == 1 ? oar1chq : oar2chq, oare = bp == 1 ? oar1e : oar2e, oarmax = bp == 1 ? oar1max : oar2max;
        std::string n = std::to_string(bp);
        features["OTHER"+n+"_POS_DIST"] = other.found ? double(std::abs(record->pos-other.start)) : NAN_VALUE;
        // Ratios use raw counts. Support is uncapped: MAX spans donor breakpoints and assigned VID associations,
        // whereas the selected donor's AR is classified support at this target breakpoint index.
        features["OAR"+n+"MAX_OVER_OAR"+n] = oarmax/std::max(1.0, oar); features["OAR"+n+"MAX_OVER_OTHER"+n+"_AR"] = oarmax/std::max(1.0, other.ar);
        features["OAR"+n] = piecewise_normalise(oar, min_depth, max_depth);
        features["OTHER"+n+"_AR"] = piecewise_normalise(other.ar, min_depth, max_depth); features["OTHER"+n+"_ARC"] = piecewise_normalise(other.arc, min_depth, max_depth); features["OTHER"+n+"_ARCHQ"] = piecewise_normalise(other.archq, min_depth, max_depth); features["OTHER"+n+"_ARE"] = piecewise_normalise(other.are, min_depth, max_depth);
        features["OTHER"+n+"_MIN_ARCHQ"] = piecewise_normalise(other.min_archq, min_depth, max_depth); features["OTHER"+n+"_MIN_AR_OVER_NAR"] = other.min_ar_over_nar; features["OTHER"+n+"_MIN_ARC_OVER_NARC"] = other.min_arc_over_narc; features["OTHER"+n+"_MIN_ARE_OVER_NARE"] = other.min_are_over_nare;
        features["OTHER"+n+"_AAS_ARS_DIFF_TO_LEN"] = other.aas_ars_diff_to_len; features["OTHER"+n+"_XAAS_XARS_DIFF_TO_LEN"] = other.xaas_xars_diff_to_len;
        features["OTHER"+n+"_AR1_OVER_RR1"] = other.ar1_over_rr1;
        features["OTHER"+n+"_AR1CMHQSPAN_1"] = other.ar1cmhqspan.first; features["OTHER"+n+"_AR1CMHQSPAN_2"] = other.ar1cmhqspan.second;
        features["OAR"+n+"C"] = piecewise_normalise(oarc, min_depth, max_depth); features["OAR"+n+"CHQ"] = piecewise_normalise(oarchq, min_depth, max_depth); features["OAR"+n+"C_HQ_RATIO"] = oarchq/std::max(1.0, oarc); features["OAR"+n+"E"] = piecewise_normalise(oare, min_depth, max_depth);
    }

    double orr1 = get_format_number(hdr, record, "ORR1", 0), orr1c = get_format_number(hdr, record, "ORR1C", 0), orr1chq = get_format_number(hdr, record, "ORR1CHQ", 0), orr1e = get_format_number(hdr, record, "ORR1E", 0);
    double orr2 = get_format_number(hdr, record, "ORR2", 0), orr2c = get_format_number(hdr, record, "ORR2C", 0), orr2chq = get_format_number(hdr, record, "ORR2CHQ", 0), orr2e = get_format_number(hdr, record, "ORR2E", 0);
    bool legacy_orr = has_legacy_orr_counts(hdr);
    if (!has_format(hdr, record, "ORR2")) orr2 = orr1, orr2c = orr1c, orr2chq = orr1chq, orr2e = orr1e;
    double rr1 = get_count_number(hdr, record, "RR1", ref_factor, 0), rr1c = get_count_number(hdr, record, "RR1C", ref_factor, 0), rr1chq = get_count_number(hdr, record, "RR1CHQ", ref_factor, 0), rr1e = get_count_number(hdr, record, "RR1E", ref_factor, 0), rr1ehq = get_count_number(hdr, record, "RR1EHQ", ref_factor, 0);
    double rr1ce = get_count_number(hdr, record, "RR1CE", ref_factor, 0), rr1cehq = get_count_number(hdr, record, "RR1CEHQ", ref_factor, 0), rr1cas = get_format_number(hdr, record, "RR1CAS", NAN_VALUE), rr1css = get_format_number(hdr, record, "RR1CSS", NAN_VALUE);
    double rr2 = get_count_number(hdr, record, "RR2", ref_factor, 0), rr2c = get_count_number(hdr, record, "RR2C", ref_factor, 0), rr2chq = get_count_number(hdr, record, "RR2CHQ", ref_factor, 0), rr2e = get_count_number(hdr, record, "RR2E", ref_factor, 0), rr2ehq = get_count_number(hdr, record, "RR2EHQ", ref_factor, 0);
    double rr2ce = get_count_number(hdr, record, "RR2CE", ref_factor, 0), rr2cehq = get_count_number(hdr, record, "RR2CEHQ", ref_factor, 0), rr2cas = get_format_number(hdr, record, "RR2CAS", NAN_VALUE), rr2css = get_format_number(hdr, record, "RR2CSS", NAN_VALUE);
    bool has_rr2 = has_format(hdr, record, "RR2");
    if (!has_rr2) rr2 = rr1, rr2c = rr1c, rr2chq = rr1chq, rr2e = rr1e, rr2ehq = rr1ehq, rr2ce = rr1ce, rr2cehq = rr1cehq, rr2cas = rr1cas, rr2css = rr1css;
    for (int bp = 1; bp <= 2; bp++) {
        bool first = bp == 1;
        double rr = first ? rr1 : rr2, rrc = first ? rr1c : rr2c, rrchq = first ? rr1chq : rr2chq, rre = first ? rr1e : rr2e, rrehq = first ? rr1ehq : rr2ehq, rrce = first ? rr1ce : rr2ce, rrcehq = first ? rr1cehq : rr2cehq;
        std::string n = std::to_string(bp), prefix = "RR"+n;
        features[prefix] = piecewise_normalise(rr, min_depth, max_depth); features[prefix+"C"] = piecewise_normalise(rrc, min_depth, max_depth);
        features[prefix+"CmQ"] = !first && !has_rr2 ? features["RR1CmQ"] : get_format_number(hdr, record, (prefix+"CmQ").c_str(), NAN_VALUE); features[prefix+"CMQ"] = !first && !has_rr2 ? features["RR1CMQ"] : get_format_number(hdr, record, (prefix+"CMQ").c_str(), NAN_VALUE);
        features[prefix+"C_HQ_RATIO"] = rrchq/std::max(1.0, rrc); features[prefix+"E"] = piecewise_normalise(rre, min_depth, max_depth);
        features[prefix+"EmQ"] = !first && !has_rr2 ? features["RR1EmQ"] : get_format_number(hdr, record, (prefix+"EmQ").c_str(), NAN_VALUE); features[prefix+"EMQ"] = !first && !has_rr2 ? features["RR1EMQ"] : get_format_number(hdr, record, (prefix+"EMQ").c_str(), NAN_VALUE);
        features[prefix+"E_HQ_RATIO"] = rrehq/std::max(1.0, rre); features[prefix+"E_RATIO"] = rre/std::max(1.0, rr); features[prefix+"CE"] = piecewise_normalise(rrce, min_depth, max_depth);
        features[prefix+"CEmQ"] = !first && !has_rr2 ? features["RR1CEmQ"] : get_format_number(hdr, record, (prefix+"CEmQ").c_str(), NAN_VALUE); features[prefix+"CEMQ"] = !first && !has_rr2 ? features["RR1CEMQ"] : get_format_number(hdr, record, (prefix+"CEMQ").c_str(), NAN_VALUE);
        features[prefix+"CE_HQ_RATIO"] = rrcehq/std::max(1.0, rrce); features[prefix+"CE_RATIO"] = rrce/std::max(1.0, rrc);
        spans = !first && !has_rr2 ? std::make_pair(features["RR1CMSPAN_1"], features["RR1CMSPAN_2"]) : normalise_mate_coverage_spans(get_count_numbers(hdr, record, (prefix+"CMSPAN").c_str(), ref_factor, {0, 0}), rrc, read_len);
        features[prefix+"CMSPAN_1"] = spans.first; features[prefix+"CMSPAN_2"] = spans.second;
        spans = !first && !has_rr2 ? std::make_pair(features["RR1CMHQSPAN_1"], features["RR1CMHQSPAN_2"]) : normalise_mate_coverage_spans(get_count_numbers(hdr, record, (prefix+"CMHQSPAN").c_str(), ref_factor, {0, 0}), rrchq, read_len);
        features[prefix+"CMHQSPAN_1"] = spans.first; features[prefix+"CMHQSPAN_2"] = spans.second;
    }
    features["RR1HPMODE"] = get_format_number(hdr, record, "RR1HPMODE", NAN_VALUE); features["RR1CHPMODE"] = get_format_number(hdr, record, "RR1CHPMODE", NAN_VALUE);
    features["RR1HPMODE_RR1CHPMODE_DIFF"] = features["RR1HPMODE"]-features["RR1CHPMODE"];
    features["RR1HPMODE_REFLEN_DIFF"] = features["RR1HPMODE"]-features["REF1_HP_LEN"]; features["RR1CHPMODE_REFLEN_DIFF"] = features["RR1CHPMODE"]-features["REF1_HP_LEN"];
    for (const char* key : {"RR1CHPIQR", "RR1CHPmQ", "RR1CHPMQ", "RR1CHPAQ", "RR1CHPSQ", "RR1HP5PMR", "RR1HP3PMR"}) features[key] = get_format_number(hdr, record, key, NAN_VALUE);
    double rr1cf = get_count_number(hdr, record, "RR1CF", ref_factor, 0), rr1cr = get_count_number(hdr, record, "RR1CR", ref_factor, 0), rr2cf = has_rr2 ? get_count_number(hdr, record, "RR2CF", ref_factor, 0) : rr1cf, rr2cr = has_rr2 ? get_count_number(hdr, record, "RR2CR", ref_factor, 0) : rr1cr;
    double rr1cf_ratio = rr1cf/std::max(1.0, rr1cf+rr1cr), rr1cr_ratio = rr1cr/std::max(1.0, rr1cf+rr1cr), rr2cf_ratio = rr2cf/std::max(1.0, rr2cf+rr2cr), rr2cr_ratio = rr2cr/std::max(1.0, rr2cf+rr2cr);
    features["RRCF"] = rr1cf_ratio+rr2cf_ratio; features["RRCR"] = rr1cr_ratio+rr2cr_ratio; features["MAXRRCD"] = std::max(features["RRCF"], features["RRCR"]);

    features["ADJ_HP_LEN"] = get_info_number(hdr, record, "ADJ_HP_LEN", NAN_VALUE);
    double adj_hp_side = get_info_number(hdr, record, "ADJ_HP_SIDE", NAN_VALUE);
    double alt_forward = ar1cf_count+(has_ar2 ? ar2cf_count : ar1cf_count), alt_reverse = ar1cr_count+(has_ar2 ? ar2cr_count : ar1cr_count);
    auto adj_hp_strand = adjacent_hp_strand_features(adj_hp_side, alt_forward, alt_reverse, rr1cf+rr2cf, rr1cr+rr2cr);
    features["ADJ_HP_EXPOSED_ALT_SHARE"] = adj_hp_strand.first; features["ADJ_HP_CLEAN_ALT_FRAC"] = adj_hp_strand.second;

    double rr1cef = get_count_number(hdr, record, "RR1CEF", ref_factor, 0, std::max(1.0, rr1ce)), rr1cer = get_count_number(hdr, record, "RR1CER", ref_factor, 0, std::max(1.0, rr1ce));
    double rr2cef = has_rr2 ? get_count_number(hdr, record, "RR2CEF", ref_factor, 0, std::max(1.0, rr2ce)) : rr1cef, rr2cer = has_rr2 ? get_count_number(hdr, record, "RR2CER", ref_factor, 0, std::max(1.0, rr2ce)) : rr1cer;
    features["RRCEF"] = rr1cef+rr2cef; features["RRCER"] = rr1cer+rr2cer; features["MAXRRCED"] = std::max(features["RRCEF"], features["RRCER"]);
    double rr1ef = get_count_number(hdr, record, "RR1EF", ref_factor, 0, std::max(1.0, rr1e)), rr1er = get_count_number(hdr, record, "RR1ER", ref_factor, 0, std::max(1.0, rr1e));
    double rr2ef = has_rr2 ? get_count_number(hdr, record, "RR2EF", ref_factor, 0, std::max(1.0, rr2e)) : rr1ef, rr2er = has_rr2 ? get_count_number(hdr, record, "RR2ER", ref_factor, 0, std::max(1.0, rr2e)) : rr1er;
    features["RREF"] = rr1ef+rr2ef; features["RRER"] = rr1er+rr2er; features["MAXRRED"] = std::max(features["RREF"], features["RRER"]);

    // Subtract the donor classifications for overlap reads and retain their target REF classifications.
    double orr_weight = legacy_orr ? 0 : 1;
    double nar1 = rr1+oar1-orr1*orr_weight, nar1c = rr1c+oar1c-orr1c*orr_weight, nar1chq = rr1chq+oar1chq-orr1chq*orr_weight, nar1ce = rr1ce+oar1e-orr1e*orr_weight, nar1e = rr1e+oar1e-orr1e*orr_weight;
    double nar2 = rr2+oar2-orr2*orr_weight, nar2c = rr2c+oar2c-orr2c*orr_weight, nar2chq = rr2chq+oar2chq-orr2chq*orr_weight, nar2ce = rr2ce+oar2e-orr2e*orr_weight, nar2e = rr2e+oar2e-orr2e*orr_weight;
    for (int bp = 1; bp <= 2; bp++) {
        std::string n = std::to_string(bp); double nar = bp == 1 ? nar1 : nar2, narc = bp == 1 ? nar1c : nar2c, narchq = bp == 1 ? nar1chq : nar2chq, narce = bp == 1 ? nar1ce : nar2ce, nare = bp == 1 ? nar1e : nar2e;
        features["NAR"+n] = piecewise_normalise(nar, min_depth, max_depth); features["NAR"+n+"C"] = piecewise_normalise(narc, min_depth, max_depth); features["NAR"+n+"CHQ"] = piecewise_normalise(narchq, min_depth, max_depth);
        features["NAR"+n+"C_HQ_RATIO"] = narchq/std::max(1.0, narc); features["NAR"+n+"CE"] = piecewise_normalise(narce, min_depth, max_depth); features["NAR"+n+"E"] = piecewise_normalise(nare, min_depth, max_depth);
    }
    double er = get_format_number(hdr, record, "ER", 0), erhq = get_format_number(hdr, record, "ERHQ", 0), er1_total = er+ar1+rr1, er2_total = er+ar2+rr2;
    features["ER1_DEVIATION"] = er1_total > 0 ? er/er1_total-(1-exp_alt_reads_freq1) : NAN_VALUE; features["ER2_DEVIATION"] = er2_total > 0 ? er/er2_total-(1-exp_alt_reads_freq2) : NAN_VALUE; features["ER_HQ_RATIO"] = er > 0 ? erhq/er : NAN_VALUE;
    features["AR1_RR1_CAS_Z_SCORE"] = calculate_z_score(ar1cas, ar1css, ar1c, rr1cas, rr1css, rr1c); features["AR2_RR2_CAS_Z_SCORE"] = calculate_z_score(ar2cas, ar2css, ar2c, rr2cas, rr2css, rr2c);
    double ar1caq = get_format_number(hdr, record, "AR1CAQ", NAN_VALUE), ar1csq = get_format_number(hdr, record, "AR1CSQ", NAN_VALUE);
    double ar2caq = has_ar2 ? get_format_number(hdr, record, "AR2CAQ", NAN_VALUE) : ar1caq, ar2csq = has_ar2 ? get_format_number(hdr, record, "AR2CSQ", NAN_VALUE) : ar1csq;
    double rr1caq = get_format_number(hdr, record, "RR1CAQ", NAN_VALUE), rr1csq = get_format_number(hdr, record, "RR1CSQ", NAN_VALUE);
    double rr2caq = has_rr2 ? get_format_number(hdr, record, "RR2CAQ", NAN_VALUE) : rr1caq, rr2csq = has_rr2 ? get_format_number(hdr, record, "RR2CSQ", NAN_VALUE) : rr1csq;
    features["AR1_RR1_CAQ_Z_SCORE"] = calculate_z_score(ar1caq, ar1csq, ar1c, rr1caq, rr1csq, rr1c);
    features["AR2_RR2_CAQ_Z_SCORE"] = calculate_z_score(ar2caq, ar2csq, ar2c, rr2caq, rr2csq, rr2c);

#define ADD_RATIO(NAME, NUM, DEN) features[NAME] = (NUM)/std::max(1.0, (DEN))
    features["AR1_OVER_RR1"] = alt_read_fraction(ar1, rr1); ADD_RATIO("AR2_OVER_RR2", ar2, ar2+rr2); ADD_RATIO("AR1C_OVER_RR1C", ar1c, ar1c+rr1c); ADD_RATIO("AR2C_OVER_RR2C", ar2c, ar2c+rr2c);
    ADD_RATIO("AR1CE_OVER_RR1CE", ar1ce, ar1ce+rr1ce); ADD_RATIO("AR2CE_OVER_RR2CE", ar2ce, ar2ce+rr2ce); ADD_RATIO("AR1E_OVER_RR1E", ar1e, ar1e+rr1e); ADD_RATIO("AR2E_OVER_RR2E", ar2e, ar2e+rr2e);
    ADD_RATIO("AR1_OVER_OAR1", ar1, ar1+oar1); ADD_RATIO("AR2_OVER_OAR2", ar2, ar2+oar2); ADD_RATIO("AR1C_OVER_OAR1C", ar1c, ar1c+oar1c); ADD_RATIO("AR2C_OVER_OAR2C", ar2c, ar2c+oar2c);
    ADD_RATIO("AR1CE_OVER_OAR1E", ar1ce, ar1ce+oar1e); ADD_RATIO("AR2CE_OVER_OAR2E", ar2ce, ar2ce+oar2e); ADD_RATIO("AR1E_OVER_OAR1E", ar1e, ar1e+oar1e); ADD_RATIO("AR2E_OVER_OAR2E", ar2e, ar2e+oar2e);
    ADD_RATIO("OAR1_OVER_NAR1", oar1, nar1); ADD_RATIO("OAR2_OVER_NAR2", oar2, nar2); ADD_RATIO("OAR1C_OVER_NAR1C", oar1c, nar1c); ADD_RATIO("OAR2C_OVER_NAR2C", oar2c, nar2c);
    ADD_RATIO("OAR1E_OVER_NAR1CE", oar1e, nar1ce); ADD_RATIO("OAR2E_OVER_NAR2CE", oar2e, nar2ce); ADD_RATIO("OAR1E_OVER_NAR1E", oar1e, nar1e); ADD_RATIO("OAR2E_OVER_NAR2E", oar2e, nar2e);
    ADD_RATIO("OAR1_OVER_TOTAL1", oar1, nar1+ar1); ADD_RATIO("OAR2_OVER_TOTAL2", oar2, nar2+ar2); ADD_RATIO("OAR1C_OVER_TOTAL1C", oar1c, nar1c+ar1c); ADD_RATIO("OAR2C_OVER_TOTAL2C", oar2c, nar2c+ar2c);
    ADD_RATIO("OAR1E_OVER_TOTAL1CE", oar1e, nar1ce+ar1ce); ADD_RATIO("OAR2E_OVER_TOTAL2CE", oar2e, nar2ce+ar2ce); ADD_RATIO("OAR1E_OVER_TOTAL1E", oar1e, nar1e+ar1e); ADD_RATIO("OAR2E_OVER_TOTAL2E", oar2e, nar2e+ar2e);
    ADD_RATIO("ORR1_RATIO", orr1, rr1); ADD_RATIO("ORR2_RATIO", orr2, rr2); ADD_RATIO("ORR1C_RATIO", orr1c, rr1); ADD_RATIO("ORR2C_RATIO", orr2c, rr2); ADD_RATIO("ORR1E_RATIO", orr1e, rr1); ADD_RATIO("ORR2E_RATIO", orr2e, rr2);
    ADD_RATIO("AR1_OVER_NAR1", ar1, ar1+nar1); ADD_RATIO("AR2_OVER_NAR2", ar2, ar2+nar2); ADD_RATIO("AR1C_OVER_NAR1C", ar1c, ar1c+nar1c); ADD_RATIO("AR2C_OVER_NAR2C", ar2c, ar2c+nar2c);
    ADD_RATIO("AR1CE_OVER_NAR1CE", ar1ce, ar1ce+nar1ce); ADD_RATIO("AR2CE_OVER_NAR2CE", ar2ce, ar2ce+nar2ce); ADD_RATIO("AR1E_OVER_NAR1E", ar1e, ar1e+nar1e); ADD_RATIO("AR2E_OVER_NAR2E", ar2e, ar2e+nar2e);
#undef ADD_RATIO

    std::vector<double> md = get_format_numbers(hdr, record, "MD", {0, 0, 0, 0});
    double aju = get_count_number(hdr, record, "AJU", alt_factor, NAN_VALUE), rju = get_count_number(hdr, record, "RJU", ref_factor, NAN_VALUE);
    features["AJU_OVER_DEPTH"] = std::isnan(aju) ? NAN_VALUE : aju/std::max(1.0, (md[0]+md[3])/2);
    features["AJU_FRAC"] = std::isnan(aju) || std::isnan(rju) ? NAN_VALUE : aju/std::max(1.0, aju+rju);
    features["MDLF"] = piecewise_normalise(md[0], min_depth, max_depth); features["MDSP"] = piecewise_normalise(md[1], min_depth, max_depth); features["MDSF"] = piecewise_normalise(md[2], min_depth, max_depth); features["MDRF"] = piecewise_normalise(md[3], min_depth, max_depth);
    features["MDSP_OVER_MDLF"] = md[1]/std::max(1.0, md[0]); features["MDSF_OVER_MDRF"] = md[2]/std::max(1.0, md[3]);
    std::vector<double> mdhq = get_format_numbers(hdr, record, "MDHQ", {0, 0, 0, 0});
    features["MDLFHQ"] = piecewise_normalise(mdhq[0], min_depth, max_depth); features["MDSPHQ"] = piecewise_normalise(mdhq[1], min_depth, max_depth); features["MDSFHQ"] = piecewise_normalise(mdhq[2], min_depth, max_depth); features["MDRFHQ"] = piecewise_normalise(mdhq[3], min_depth, max_depth);
    features["MDSP_OVER_MDLF_HQ"] = piecewise_normalise(mdhq[1]-mdhq[0], min_depth, max_depth); features["MDSF_OVER_MDRF_HQ"] = piecewise_normalise(mdhq[2]-mdhq[3], min_depth, max_depth);
    std::vector<double> clmd = get_format_numbers(hdr, record, "CLMD", {0, 0}), clmdhq = get_format_numbers(hdr, record, "CLMDHQ", {0, 0});
    features["MDLC"] = piecewise_normalise(clmd[0], min_depth, max_depth); features["MDRC"] = piecewise_normalise(clmd[1], min_depth, max_depth); features["MDLCHQ"] = piecewise_normalise(clmdhq[0], min_depth, max_depth); features["MDRCHQ"] = piecewise_normalise(clmdhq[1], min_depth, max_depth);
    features["KS_PVAL"] = get_format_number(hdr, record, "KSPVAL", NAN_VALUE); features["SIZE_NORM"] = NAN_VALUE;
    if (has_format(hdr, record, "MAXSIZE")) {
        double min_size = get_format_number(hdr, record, "MINSIZE", 0), max_size = get_format_number(hdr, record, "MAXSIZE", 0);
        features["SIZE_NORM"] = max_size == min_size ? svlen/2-min_size : (svlen/2-min_size)/(max_size-min_size);
    }

    double min_disc_pairs, max_disc_pairs;
    if (svtype == "DEL") {
        std::string key = std::to_string((int)std::max(0.0, max_is-svlen));
        min_disc_pairs = stats.at("min_pairs_crossing_gap").at(key); max_disc_pairs = stats.at("max_pairs_crossing_gap").at(key);
    } else if (svtype == "INS" && (source == "DE_NOVO_ASSEMBLY" || source == "REFERENCE_GUIDED_ASSEMBLY")) {
        std::string key = std::to_string((int)std::min<double>(max_is, svinslen));
        min_disc_pairs = stats.at("min_disc_pairs_by_insertion_size").at(key); max_disc_pairs = stats.at("max_disc_pairs_by_insertion_size").at(key);
    } else min_disc_pairs = min_pairs_crossing_point, max_disc_pairs = max_pairs_crossing_point;
    double min_ref_pairs = min_disc_pairs, max_ref_pairs = max_disc_pairs;
    double min_neutral_pairs = min_disc_pairs, max_neutral_pairs = max_disc_pairs;
    if (svtype == "DEL") {
        double deletion_len = std::abs(get_main_svlen(hdr, record));
        std::string key = std::to_string((int)std::min<double>(max_is, std::max(0.0, get_stat(stats, "min_is", ".")+deletion_len)));
        min_neutral_pairs = stats.at("min_pairs_crossing_gap").at(key); max_neutral_pairs = stats.at("max_pairs_crossing_gap").at(key);
        // Convert the strict RSP insert-size cutoff to an inclusive prefix bound.
        key = std::to_string((int)std::min<double>(max_is, std::max(0.0, get_stat(stats, "min_is", ".")+deletion_len-1)));
        min_ref_pairs = stats.at("min_pairs_crossing_isize_leq").at(key); max_ref_pairs = stats.at("max_pairs_crossing_isize_leq").at(key);
    } else if (svtype == "INS") {
        double insertion_len = get_main_svlen(hdr, record);
        std::string key = std::to_string((int)std::min<double>(max_is, std::max(0.0, max_is-insertion_len)));
        min_neutral_pairs = stats.at("min_pairs_crossing_isize_leq").at(key); max_neutral_pairs = stats.at("max_pairs_crossing_isize_leq").at(key);
    }

    double asp1, asp1nma1, asp1nma2, asp1nms1, asp1nms2, asp2, asp2nma1, asp2nma2, asp2nms1, asp2nms2;
    double rsp1, rsp1nma1, rsp1nma2, rsp1nms1, rsp1nms2, rsp2, rsp2nma1, rsp2nma2, rsp2nms1, rsp2nms2;
    double nsp1, nsp1nma1, nsp1nma2, nsp1nms1, nsp1nms2, nsp2, nsp2nma1, nsp2nma2, nsp2nms1, nsp2nms2;
    add_read_pair_features(features, hdr, record, "ASP1", min_disc_pairs, max_disc_pairs, asp1, asp1nma1, asp1nma2, asp1nms1, asp1nms2);
    add_read_pair_features(features, hdr, record, "ASP2", min_disc_pairs, max_disc_pairs, asp2, asp2nma1, asp2nma2, asp2nms1, asp2nms2);
    add_read_pair_features(features, hdr, record, "RSP1", min_ref_pairs, max_ref_pairs, rsp1, rsp1nma1, rsp1nma2, rsp1nms1, rsp1nms2);
    add_read_pair_features(features, hdr, record, "RSP2", min_ref_pairs, max_ref_pairs, rsp2, rsp2nma1, rsp2nma2, rsp2nms1, rsp2nms2);
    add_read_pair_features(features, hdr, record, "NSP1", min_neutral_pairs, max_neutral_pairs, nsp1, nsp1nma1, nsp1nma2, nsp1nms1, nsp1nms2);
    add_read_pair_features(features, hdr, record, "NSP2", min_neutral_pairs, max_neutral_pairs, nsp2, nsp2nma1, nsp2nma2, nsp2nms1, nsp2nms2);
    features["ASP1_ASP2_RATIO"] = std::max(asp1, asp2)/std::max(1.0, asp1+asp2);
    std::vector<double> asp1span = get_format_numbers(hdr, record, "ASP1SPAN", {0, 0}), asp2span = get_format_numbers(hdr, record, "ASP2SPAN", {0, 0});
    features["ASP1SPAN_1"] = asp1span[0]/max_is; features["ASP2SPAN_2"] = asp2span[1]/max_is;
    features["ASP1SPAN_2"] = asp1span[1]/(svtype == "INS" ? std::max<double>(1, std::max<int64_t>(max_is, svinslen)) : max_is);
    features["ASP2SPAN_1"] = asp2span[0]/(svtype == "INS" ? std::max<double>(1, std::max<int64_t>(max_is, svinslen)) : max_is);

    if (!has_format(hdr, record, "ASP2")) asp2 = asp1, asp2nma1 = asp1nma1, asp2nma2 = asp1nma2, asp2nms1 = asp1nms1, asp2nms2 = asp1nms2;
    if (!has_format(hdr, record, "RSP2")) rsp2 = rsp1, rsp2nma1 = rsp1nma1, rsp2nma2 = rsp1nma2, rsp2nms1 = rsp1nms1, rsp2nms2 = rsp1nms2;
    if (!has_format(hdr, record, "NSP2")) nsp2 = nsp1, nsp2nma1 = nsp1nma1, nsp2nma2 = nsp1nma2, nsp2nms1 = nsp1nms1, nsp2nms2 = nsp1nms2;
    features["ASP1_OVER_RSP1"] = asp1/std::max(1.0, asp1+rsp1); features["ASP2_OVER_RSP2"] = asp2/std::max(1.0, asp2+rsp2);
#define ADD_Z(NAME, M1, S1, N1, M2, S2, N2) features[NAME] = calculate_z_score(M1, S1, N1, M2, S2, N2)
    ADD_Z("ASP1_RSP1_1_NM_Z_SCORE", asp1nma1, asp1nms1, asp1, rsp1nma1, rsp1nms1, rsp1); ADD_Z("ASP1_RSP1_2_NM_Z_SCORE", asp1nma2, asp1nms2, asp1, rsp1nma2, rsp1nms2, rsp1);
    ADD_Z("ASP2_RSP2_1_NM_Z_SCORE", asp2nma1, asp2nms1, asp2, rsp2nma1, rsp2nms1, rsp2); ADD_Z("ASP2_RSP2_2_NM_Z_SCORE", asp2nma2, asp2nms2, asp2, rsp2nma2, rsp2nms2, rsp2);
    ADD_Z("ASP1_NSP1_1_NM_Z_SCORE", asp1nma1, asp1nms1, asp1, nsp1nma1, nsp1nms1, nsp1); ADD_Z("ASP1_NSP1_2_NM_Z_SCORE", asp1nma2, asp1nms2, asp1, nsp1nma2, nsp1nms2, nsp1);
    ADD_Z("ASP2_NSP2_1_NM_Z_SCORE", asp2nma1, asp2nms1, asp2, nsp2nma1, nsp2nms1, nsp2); ADD_Z("ASP2_NSP2_2_NM_Z_SCORE", asp2nma2, asp2nms2, asp2, nsp2nma2, nsp2nms2, nsp2);

    double ssp1, ssp1nma1, ssp1nma2, ssp1nms1, ssp1nms2, ssp2, ssp2nma1, ssp2nma2, ssp2nms1, ssp2nms2;
    add_read_pair_features(features, hdr, record, "SSP1", min_disc_pairs, max_disc_pairs, ssp1, ssp1nma1, ssp1nma2, ssp1nms1, ssp1nms2);
    add_read_pair_features(features, hdr, record, "SSP2", min_disc_pairs, max_disc_pairs, ssp2, ssp2nma1, ssp2nma2, ssp2nms1, ssp2nms2);
    if (svtype == "DEL" || svtype == "INS") ssp1nma2 = NAN_VALUE, ssp2nma1 = NAN_VALUE;
    else if (svtype == "DUP") ssp1nma1 = NAN_VALUE, ssp2nma2 = NAN_VALUE;
    ADD_Z("SSP1_RSP1_1_NM_Z_SCORE", ssp1nma1, ssp1nms1, ssp1, rsp1nma1, rsp1nms1, rsp1); ADD_Z("SSP1_RSP1_2_NM_Z_SCORE", ssp1nma2, ssp1nms2, ssp1, rsp1nma2, rsp1nms2, rsp1);
    ADD_Z("SSP2_RSP2_1_NM_Z_SCORE", ssp2nma1, ssp2nms1, ssp2, rsp2nma1, rsp2nms1, rsp2); ADD_Z("SSP2_RSP2_2_NM_Z_SCORE", ssp2nma2, ssp2nms2, ssp2, rsp2nma2, rsp2nms2, rsp2);
#undef ADD_Z
    add_consensus_alignment_features(features, hdr, record, "", read_len);
    add_consensus_alignment_features(features, hdr, record, "X", read_len);
    features["HP_RUN_S_NORM"] = get_format_number(hdr, record, "HPRSN", NAN_VALUE);
    if (model_name == "HP") add_hp_dosage_features(features, hdr, record);

    std::vector<double> values;
    values.reserve(feature_names.size());
    for (const std::string& feature_name : feature_names) {
        auto it = features.find(feature_name);
        if (it == features.end()) throw std::runtime_error("Feature '" + feature_name + "' required for model " + model_name + " is not produced by extract_features.");
        values.push_back(it->second);
    }
    return values;
}

std::map<std::string, model_data_t> load_model_features(const std::string& model_stage_dir) {
    DIR* dir = opendir(model_stage_dir.c_str());
    if (dir == NULL) throw std::runtime_error("Failed to open model directory " + model_stage_dir + ".");
    std::map<std::string, model_data_t> models;
    dirent* entry;
    while ((entry = readdir(dir)) != NULL) {
        std::string fname = entry->d_name;
        if (fname.size() < 9 || fname.substr(fname.size()-9) != ".features") continue;
        std::string model_name = fname.substr(0, fname.size()-9);
        std::ifstream in(model_stage_dir+"/"+fname);
        if (!in) { closedir(dir); throw std::runtime_error("Failed to open " + model_stage_dir+"/"+fname + "."); }
        std::string feature_name;
        while (std::getline(in, feature_name)) if (!feature_name.empty()) models[model_name].feature_names.push_back(feature_name);
    }
    closedir(dir);
    if (models.empty()) throw std::runtime_error("No .features files found in " + model_stage_dir + ".");
    return models;
}

bcf_srs_t* open_region_reader(const std::string& vcf_fname, const std::string& chrom) {
    bcf_srs_t* reader = bcf_sr_init();
    bcf_sr_set_opt(reader, BCF_SR_REQUIRE_IDX);
    std::string region = "{"+chrom+"}";
    if (bcf_sr_set_regions(reader, region.c_str(), 0) < 0 || !bcf_sr_add_reader(reader, vcf_fname.c_str())) {
        std::string error = bcf_sr_strerror(reader->errnum);
        bcf_sr_destroy(reader);
        throw std::runtime_error("Failed to open " + vcf_fname + " for chromosome " + chrom + ": " + error + ".");
    }
    return reader;
}

std::unordered_map<std::string, std::vector<alt_read_metrics_t>> load_alt_read_metrics(const std::string& vcf_fname, const std::string& chrom, int read_len) {
    bcf_srs_t* reader = open_region_reader(vcf_fname, chrom);
    bcf_hdr_t* hdr = reader->readers[0].header;
    double orr_weight = has_legacy_orr_counts(hdr) ? 0 : 1;
    std::unordered_map<std::string, std::vector<alt_read_metrics_t>> alt_reads_by_vid;
    while (bcf_sr_next_line(reader)) {
        bcf1_t* record = bcf_sr_get_line(reader, 0);
        bcf_unpack(record, BCF_UN_ALL);
        double alt_factor = get_format_number(hdr, record, "HPAF", 1.0), ref_factor = get_format_number(hdr, record, "HPRF", 1.0);
        double ar1 = get_count_number(hdr, record, "AR1", alt_factor, 0), ar2 = get_count_number(hdr, record, "AR2", alt_factor, ar1);
        double rr1 = get_count_number(hdr, record, "RR1", ref_factor, 0), rr2 = get_count_number(hdr, record, "RR2", ref_factor, rr1), rr1c = get_count_number(hdr, record, "RR1C", ref_factor, 0), rr2c = get_count_number(hdr, record, "RR2C", ref_factor, rr1c), rr1e = get_count_number(hdr, record, "RR1E", ref_factor, 0), rr2e = get_count_number(hdr, record, "RR2E", ref_factor, rr1e);
        double ar1c = get_count_number(hdr, record, "AR1C", alt_factor, 0), ar2c = get_count_number(hdr, record, "AR2C", alt_factor, ar1c), ar1chq = get_count_number(hdr, record, "AR1CHQ", alt_factor, 0), ar2chq = get_count_number(hdr, record, "AR2CHQ", alt_factor, ar1chq), ar1e = get_count_number(hdr, record, "AR1E", alt_factor, 0), ar2e = get_count_number(hdr, record, "AR2E", alt_factor, ar1e);
        double oar1 = get_format_number(hdr, record, "OAR1", 0), oar1c = get_format_number(hdr, record, "OAR1C", 0), oar1e = get_format_number(hdr, record, "OAR1E", 0);
        double orr1 = get_format_number(hdr, record, "ORR1", 0), orr1c = get_format_number(hdr, record, "ORR1C", 0), orr1e = get_format_number(hdr, record, "ORR1E", 0);
        bool has_oar2 = has_format(hdr, record, "OAR2"), has_orr2 = has_format(hdr, record, "ORR2");
        double oar2 = has_oar2 ? get_format_number(hdr, record, "OAR2", 0) : oar1, oar2c = has_oar2 ? get_format_number(hdr, record, "OAR2C", 0) : oar1c, oar2e = has_oar2 ? get_format_number(hdr, record, "OAR2E", 0) : oar1e;
        double orr2 = has_orr2 ? get_format_number(hdr, record, "ORR2", 0) : orr1, orr2c = has_orr2 ? get_format_number(hdr, record, "ORR2C", 0) : orr1c, orr2e = has_orr2 ? get_format_number(hdr, record, "ORR2E", 0) : orr1e;
        std::string id = record->d.id == NULL ? "." : record->d.id;
        auto ar1cmhqspan = normalise_mate_coverage_spans(get_count_numbers(hdr, record, "AR1CMHQSPAN", alt_factor, {0, 0}), ar1chq, read_len);
        alt_reads_by_vid[normalize_sv_id(id)].push_back({ar1, ar2, ar1c, ar2c, ar1chq, ar2chq, ar1e, ar2e, gt_as_homopolymer(hdr, record), bcf_seqname(hdr, record), record->pos, record_stop(record), rr1+oar1-orr1*orr_weight, rr2+oar2-orr2*orr_weight, rr1c+oar1c-orr1c*orr_weight, rr2c+oar2c-orr2c*orr_weight, rr1e+oar1e-orr1e*orr_weight, rr2e+oar2e-orr2e*orr_weight, consensus_alt_ref_score_diff_to_len(hdr, record, "X"), has_extension_evidence(hdr, record), consensus_alt_ref_score_diff_to_len(hdr, record, ""), has_assembly_evidence(hdr, record), get_indel_repeat_unit(hdr, record), alt_read_fraction(ar1, rr1), ar1cmhqspan});
    }
    bcf_sr_destroy(reader);
    return alt_reads_by_vid;
}

std::map<std::string, model_data_t> process_chrom(const std::string& vcf_fname, const std::string& chrom, const stats_t& stats, const std::map<std::string, model_data_t>& model_definitions) {
    std::unordered_map<std::string, std::vector<alt_read_metrics_t>> alt_reads_by_vid = load_alt_read_metrics(vcf_fname, chrom, get_stat(stats, "read_len", "."));
    std::map<std::string, model_data_t> models = model_definitions;
    bcf_srs_t* reader = open_region_reader(vcf_fname, chrom);
    bcf_hdr_t* hdr = reader->readers[0].header;
    uint64_t record_idx = 0;
    while (bcf_sr_next_line(reader)) {
        bcf1_t* record = bcf_sr_get_line(reader, 0);
        bcf_unpack(record, BCF_UN_ALL);
        uint64_t record_key = (uint64_t(uint32_t(record->rid))<<32)|record_idx++;
        if (get_svtype(hdr, record).find("INV") == 0) continue;
        std::string model_name = get_model_name(hdr, record, get_stat(stats, "max_is", chrom), get_stat(stats, "read_len", chrom));
        auto model_it = models.find(model_name);
        if (model_it == models.end()) { bcf_sr_destroy(reader); throw std::runtime_error("No .features file found for model " + model_name + "."); }
        std::vector<double> values = record_to_features(hdr, record, stats, model_it->second.feature_names, alt_reads_by_vid);
        model_it->second.variant_ids.push_back(generate_id(hdr, record, model_name));
        model_it->second.record_keys.push_back(record_key);
        model_it->second.values.insert(model_it->second.values.end(), values.begin(), values.end());
    }
    bcf_sr_destroy(reader);
    return models;
}

bool file_exists(const std::string& fname) {
    std::ifstream in(fname, std::ios::binary);
    return in.good();
}

tbx_t* load_or_build_index(const std::string& vcf_fname, int n_threads) {
    bool index_exists = file_exists(vcf_fname+".csi") || file_exists(vcf_fname+".tbi");
    tbx_t* index = index_exists ? tbx_index_load(vcf_fname.c_str()) : NULL;
    if (index != NULL) return index;

    std::cerr << (index_exists ? "Rebuilding unusable index for " : "Building index for ") << vcf_fname << ".\n";
    std::string index_fname = vcf_fname+".csi";
    std::string temp_index_fname = index_fname+".tmp."+std::to_string((long long)getpid());
    int result = tbx_index_build3(vcf_fname.c_str(), temp_index_fname.c_str(), 14, n_threads, &tbx_conf_vcf);
    if (result != 0) {
        std::remove(temp_index_fname.c_str());
        if (result == -2) throw std::runtime_error("Cannot index " + vcf_fname + ": the VCF is not BGZF-compressed.");
        throw std::runtime_error("Failed to build an index for " + vcf_fname + ". Ensure that the VCF is coordinate-sorted and its directory is writable.");
    }
    if (std::rename(temp_index_fname.c_str(), index_fname.c_str()) != 0) {
        int rename_error = errno;
        std::remove(temp_index_fname.c_str());
        index = tbx_index_load(vcf_fname.c_str());
        if (index != NULL) return index;
        throw std::runtime_error("Failed to install the index for " + vcf_fname + ": " + std::strerror(rename_error) + ".");
    }
    index = tbx_index_load(vcf_fname.c_str());
    if (index == NULL) throw std::runtime_error("Built an index for " + vcf_fname + " but failed to load it.");
    return index;
}

void extract_features(const std::string& vcf_fname, const std::string& stats_fname, const std::string& model_stage_dir, const std::string& output_fname, int n_threads) {
    htsFile* vcf = bcf_open(vcf_fname.c_str(), "r");
    if (vcf == NULL) throw std::runtime_error("Failed to open " + vcf_fname + ".");
    bcf_hdr_t* hdr = bcf_hdr_read(vcf);
    bcf_close(vcf);
    if (hdr == NULL) throw std::runtime_error("Failed to read VCF header from " + vcf_fname + ".");
    int hp_id = bcf_hdr_id2int(hdr, BCF_DT_ID, "SVHPF");
    if (bcf_hdr_nsamples(hdr) != 1 || !bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, hp_id) ||
        bcf_hdr_id2type(hdr, BCF_HL_FMT, hp_id) != BCF_HT_STR ||
        bcf_hdr_id2length(hdr, BCF_HL_FMT, hp_id) != BCF_VL_FIXED ||
        bcf_hdr_id2number(hdr, BCF_HL_FMT, hp_id) != 1) {
        bcf_hdr_destroy(hdr);
        throw std::runtime_error("Expected a single-sample VCF with FORMAT/SVHPF (Number=1, Type=String).");
    }
    for (const char* tag : {"AJU", "RJU"}) {
        int id = bcf_hdr_id2int(hdr, BCF_DT_ID, tag);
        if (!bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, id)) {
            bcf_hdr_destroy(hdr);
            throw std::runtime_error(std::string("Input VCF header lacks FORMAT/") + tag + ".");
        }
    }
    bcf_hdr_destroy(hdr);
    stats_t stats = load_stats(stats_fname);
    const std::map<std::string, model_data_t> model_definitions = load_model_features(model_stage_dir);
    std::map<std::string, model_data_t> models = model_definitions;
    tbx_t* index = load_or_build_index(vcf_fname, n_threads);
    std::vector<std::string> chroms;
    int nseq = 0;
    const char** seqnames = tbx_seqnames(index, &nseq);
    for (int rid = 0; rid < nseq; rid++) chroms.push_back(seqnames[rid]);
    free(seqnames);
    tbx_destroy(index);
    ctpl::thread_pool pool(n_threads);
    std::vector<std::future<std::map<std::string, model_data_t>>> futures;
    for (const std::string& chrom : chroms) futures.push_back(pool.push([&, chrom](int) { return process_chrom(vcf_fname, chrom, stats, model_definitions); }));
    for (std::future<std::map<std::string, model_data_t>>& future : futures) {
        std::map<std::string, model_data_t> chrom_models = future.get();
        for (auto& model_entry : chrom_models) {
            model_data_t& dest = models.at(model_entry.first);
            model_data_t& src = model_entry.second;
            dest.variant_ids.insert(dest.variant_ids.end(), src.variant_ids.begin(), src.variant_ids.end());
            dest.record_keys.insert(dest.record_keys.end(), src.record_keys.begin(), src.record_keys.end());
            dest.values.insert(dest.values.end(), src.values.begin(), src.values.end());
        }
    }

    std::ofstream out(output_fname, std::ios::binary);
    if (!out) throw std::runtime_error("Failed to create " + output_fname + ".");
    const char magic[8] = {'S', 'V', 'F', 'E', 'A', 'T', '2', '\0'};
    out.write(magic, sizeof(magic));
    uint32_t n_models = models.size();
    out.write((char*)&n_models, sizeof(n_models));
    for (const auto& model_entry : models) {
        const std::string& model_name = model_entry.first;
        const model_data_t& model = model_entry.second;
        uint32_t name_len = model_name.size(), n_features = model.feature_names.size();
        uint64_t n_variants = model.variant_ids.size();
        out.write((char*)&name_len, sizeof(name_len)); out.write(model_name.data(), name_len);
        out.write((char*)&n_variants, sizeof(n_variants)); out.write((char*)&n_features, sizeof(n_features));
        if (n_variants > 0) out.write((char*)model.variant_ids.data(), n_variants*sizeof(uint64_t));
        if (n_variants > 0) out.write((char*)model.record_keys.data(), n_variants*sizeof(uint64_t));
        if (!model.values.empty()) out.write((char*)model.values.data(), model.values.size()*sizeof(double));
    }
    if (!out) throw std::runtime_error("Failed while writing " + output_fname + ".");
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--list-features") {
        for (const std::string& feature_name : default_feature_names()) std::cout << feature_name << '\n';
        return 0;
    }
    if (argc != 6) {
        std::cerr << "Usage: extract_features --list-features\n"
                  << "       extract_features input.vcf.gz stats.txt model_stage_dir output.bin threads\n";
        return 1;
    }
    try {
        int n_threads = std::stoi(argv[5]);
        if (n_threads < 1) throw std::runtime_error("The number of threads must be positive.");
        extract_features(argv[1], argv[2], argv[3], argv[4], n_threads);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
