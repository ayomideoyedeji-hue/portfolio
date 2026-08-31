// gbm_filter -- select TCGA-GBM patients that have RNA-seq data and a value
//               for every clinical feature named in a user-supplied list.
//
// Standard C++17, standard library only. No third-party dependencies.
//
// Build:  make          (or)  g++ -std=c++17 -O2 -o gbm_filter src/main.cpp
// Usage:  ./gbm_filter --input features.txt --output result.txt --data-dir data/
//
// See README.tex for the full description.

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

const char* const kProgram = "gbm_filter";
const char* const kVersion = "1.0.0";

// --------------------------------------------------------------------------
// Small string utilities
// --------------------------------------------------------------------------

std::string trim(const std::string& s) {
    std::size_t b = 0;
    std::size_t e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

std::string stripQuotes(const std::string& s) {
    if (s.size() >= 2) {
        const char f = s.front();
        const char l = s.back();
        if ((f == '"' && l == '"') || (f == '\'' && l == '\'')) {
            return s.substr(1, s.size() - 2);
        }
    }
    return s;
}

std::string toLower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

std::string toUpper(std::string s) {
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

// A field as it appears in a TSV cell: trimmed and unquoted.
std::string cleanField(const std::string& s) { return trim(stripQuotes(trim(s))); }

std::vector<std::string> splitOn(const std::string& s, char delim) {
    std::vector<std::string> out;
    std::string cur;
    for (char c : s) {
        if (c == delim) { out.push_back(cur); cur.clear(); }
        else cur.push_back(c);
    }
    out.push_back(cur);
    return out;
}

// Splits one delimited line, honouring RFC 4180 quoting: a field wrapped in
// double quotes may contain the delimiter, and a doubled quote inside such a
// field is a literal quote. The real GBM tables are comma-separated with
// quoted fields that do contain commas, so a plain split would silently
// misalign every column after the first such field.
std::vector<std::string> parseDelimited(const std::string& s, char delim) {
    std::vector<std::string> out;
    std::string cur;
    bool inQuotes = false;
    for (std::size_t i = 0; i < s.size(); ++i) {
        const char c = s[i];
        if (inQuotes) {
            if (c == '"') {
                if (i + 1 < s.size() && s[i + 1] == '"') { cur.push_back('"'); ++i; }
                else inQuotes = false;
            } else {
                cur.push_back(c);
            }
        } else if (c == '"') {
            inQuotes = true;
        } else if (c == delim) {
            out.push_back(trim(cur));
            cur.clear();
        } else {
            cur.push_back(c);
        }
    }
    out.push_back(trim(cur));
    return out;
}

// Picks the delimiter of a table from its header line: whichever of tab or
// comma occurs more often outside quoted sections. Tab wins a tie, so a
// single-column file is still handled sensibly.
char detectDelimiter(const std::string& header) {
    std::size_t tabs = 0;
    std::size_t commas = 0;
    bool inQuotes = false;
    for (std::size_t i = 0; i < header.size(); ++i) {
        const char c = header[i];
        if (c == '"') {
            if (inQuotes && i + 1 < header.size() && header[i + 1] == '"') { ++i; continue; }
            inQuotes = !inQuotes;
        } else if (!inQuotes) {
            if (c == '\t') ++tabs;
            else if (c == ',') ++commas;
        }
    }
    return commas > tabs ? ',' : '\t';
}

std::vector<std::string> splitWhitespace(const std::string& s) {
    std::vector<std::string> out;
    std::istringstream is(s);
    std::string tok;
    while (is >> tok) out.push_back(tok);
    return out;
}

// Reads one line, tolerating CRLF line endings and a leading UTF-8 BOM.
bool readLine(std::istream& in, std::string& line) {
    if (!std::getline(in, line)) return false;
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.size() >= 3 &&
        static_cast<unsigned char>(line[0]) == 0xEF &&
        static_cast<unsigned char>(line[1]) == 0xBB &&
        static_cast<unsigned char>(line[2]) == 0xBF) {
        line.erase(0, 3);
    }
    return true;
}

// The output must be plain ASCII, and must stay a well-formed TSV, so any
// tab, newline or non-ASCII byte inside a value is neutralised.
std::string sanitizeAscii(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (unsigned char c : s) {
        if (c == '\t' || c == '\n' || c == '\r') out.push_back(' ');
        else if (c < 0x20 || c > 0x7E) out.push_back('?');
        else out.push_back(static_cast<char>(c));
    }
    return trim(out);
}

// --------------------------------------------------------------------------
// TCGA barcode handling
// --------------------------------------------------------------------------
//
// A sample barcode looks like  TCGA-28-2513-01A-01R-1850-01
// A patient barcode looks like TCGA-28-2513
// Both identify participant 2513 at tissue-source site 28. The first three
// hyphen-separated fields are therefore the join key between the RNA-seq
// matrix and the clinical tables.

bool looksLikeTcgaBarcode(const std::string& s) {
    const std::vector<std::string> parts = splitOn(s, '-');
    if (parts.size() < 3) return false;
    if (toUpper(trim(parts[0])) != "TCGA") return false;
    return !trim(parts[1]).empty() && !trim(parts[2]).empty();
}

// TCGA-28-2513-01A-...  ->  TCGA-28-2513
std::string patientBarcode(const std::string& s) {
    const std::vector<std::string> parts = splitOn(s, '-');
    if (parts.size() < 3) return std::string();
    return toUpper(trim(parts[0])) + "-" + toUpper(trim(parts[1])) + "-" + toUpper(trim(parts[2]));
}

// TCGA-28-2513 -> 2513   (the short participant code used in the task sheet)
std::string participantCode(const std::string& patient) {
    const std::vector<std::string> parts = splitOn(patient, '-');
    return parts.size() >= 3 ? parts[2] : patient;
}

// --------------------------------------------------------------------------
// Missing-value policy
// --------------------------------------------------------------------------
//
// The task asks for patients that "have any values" for each requested item.
// An empty cell is obviously not a value. The TCGA clinical tables also encode
// absent data with bracketed placeholders -- [Not Available], [Unknown],
// [Not Applicable], [Not Evaluated], [Pending], [Discrepancy] -- which are
// likewise treated as absent. Pass --bracketed-as-value to count them.

bool isMissing(const std::string& raw, bool bracketedIsValue) {
    const std::string v = cleanField(raw);
    if (v.empty()) return true;
    if (!bracketedIsValue && v.size() >= 2 && v.front() == '[' && v.back() == ']') return true;
    static const std::set<std::string> kNullTokens = {
        "na", "n/a", "null", "nan", "-", "--", "."
    };
    return kNullTokens.count(toLower(v)) > 0;
}

// --------------------------------------------------------------------------
// Records
// --------------------------------------------------------------------------

struct PatientRecord {
    std::string barcode;      // TCGA-28-2513
    std::string participant;  // 2513
    // feature name -> distinct values, in first-seen order
    std::map<std::string, std::vector<std::string>> values;

    void add(const std::string& feature, const std::string& value) {
        std::vector<std::string>& v = values[feature];
        if (std::find(v.begin(), v.end(), value) == v.end()) v.push_back(value);
    }
};

struct Options {
    std::string inputPath;
    std::string outputPath;
    std::string dataDir = ".";
    std::string rnaseqPath;
    std::string patientPath;
    std::string followupPath;
    std::string drugPath;
    std::string format = "matrix";     // matrix | aligned | long | list
    std::string multiSep = "; ";
    bool bracketedAsValue = false;
    bool quiet = false;
};

std::string joinPath(const std::string& dir, const std::string& file) {
    if (dir.empty()) return file;
    if (dir.back() == '/') return dir + file;
    return dir + "/" + file;
}

// --------------------------------------------------------------------------
// Input feature list
// --------------------------------------------------------------------------
//
// One feature per line, optionally double- or single-quoted. Blank lines and
// lines starting with '#' are ignored. Order is preserved; duplicates dropped.

bool readFeatureList(const std::string& path, std::vector<std::string>& features,
                     std::string& error) {
    std::ifstream in(path);
    if (!in) { error = "cannot open input file: " + path; return false; }

    std::set<std::string> seen;
    std::string line;
    while (readLine(in, line)) {
        const std::string name = cleanField(line);
        if (name.empty() || name[0] == '#') continue;
        if (seen.insert(name).second) features.push_back(name);
    }
    if (features.empty()) { error = "input file lists no features: " + path; return false; }
    return true;
}

// --------------------------------------------------------------------------
// RNA-seq matrix: only the header line is needed
// --------------------------------------------------------------------------
//
// The expression matrix has one row per gene and one column per sample, so it
// is large. Only its first line carries the sample barcodes, and only that line
// is read -- the gene rows are never touched.

bool readRnaSeqPatients(const std::string& path, std::set<std::string>& patients,
                        std::size_t& sampleCount, char& delimiter, std::string& error) {
    std::ifstream in(path);
    if (!in) { error = "cannot open RNA-seq file: " + path; return false; }

    std::string header;
    if (!readLine(in, header)) { error = "RNA-seq file is empty: " + path; return false; }

    delimiter = detectDelimiter(header);
    std::vector<std::string> tokens = parseDelimited(header, delimiter);
    if (tokens.size() < 2) tokens = splitWhitespace(header);   // space-separated matrix

    sampleCount = 0;
    for (const std::string& tok : tokens) {
        const std::string s = cleanField(tok);
        if (!looksLikeTcgaBarcode(s)) continue;  // skips e.g. a leading "gene_id"
        ++sampleCount;
        patients.insert(patientBarcode(s));
    }
    if (patients.empty()) {
        error = "no TCGA sample barcodes found in the header of " + path;
        return false;
    }
    return true;
}

// --------------------------------------------------------------------------
// Clinical tables
// --------------------------------------------------------------------------
//
// TCGA "biotab" files carry the machine-readable column names on line 1 and
// then one or two further descriptive header lines (display names, CDE IDs)
// before the data. Rather than assume a fixed number of header lines, any row
// whose bcr_patient_barcode field is not a real TCGA barcode is skipped, which
// works for every variant of the format.

struct ClinicalStats {
    char delimiter = '\t';
    std::size_t columnOffset = 0;
    std::size_t dataRows = 0;
    std::size_t cohortRows = 0;
};

// Reads one clinical table.
//
// Two dialects occur in the wild and both are handled without being told which
// is which:
//
//   * GDC "biotab": tab separated, unquoted, with one or two extra descriptive
//     header lines (display names, CDE identifiers) before the data.
//   * R write.csv output: comma separated, quoted, and carrying an unnamed
//     leading row-name column, so every data row has one field more than the
//     header and all columns are shifted by one.
//
// The delimiter is taken from the header line. The shift is then measured by
// testing which alignment makes the bcr_patient_barcode column actually hold
// TCGA barcodes. Any row that still fails that test is a descriptive header
// row and is skipped.
bool readClinicalFile(const std::string& path, const std::string& label,
                      const std::vector<std::string>& features,
                      const std::set<std::string>& cohort, bool bracketedAsValue,
                      std::map<std::string, PatientRecord>& out,
                      std::map<std::string, std::set<std::string>>& featureFiles,
                      ClinicalStats& stats,
                      std::vector<std::string>& warnings, std::string& error) {
    std::ifstream in(path);
    if (!in) { error = "cannot open clinical file: " + path; return false; }

    std::string header;
    if (!readLine(in, header)) { error = "clinical file is empty: " + path; return false; }

    const char delim = detectDelimiter(header);
    stats.delimiter = delim;
    const std::vector<std::string> cols = parseDelimited(header, delim);

    std::size_t barcodeCol = std::string::npos;
    for (std::size_t i = 0; i < cols.size(); ++i) {
        if (toLower(cols[i]) == "bcr_patient_barcode") { barcodeCol = i; break; }
    }
    if (barcodeCol == std::string::npos) {
        error = "no bcr_patient_barcode column in " + path;
        return false;
    }

    // Buffer a bounded number of rows to measure the column shift, then process
    // the buffer and stream the rest, so the file is never held in memory.
    const std::size_t kProbeRows = 100;
    std::vector<std::vector<std::string>> probe;
    std::string line;
    while (probe.size() < kProbeRows && readLine(in, line)) {
        if (trim(line).empty()) continue;
        probe.push_back(parseDelimited(line, delim));
    }

    std::size_t offset = 0;
    std::size_t bestHits = 0;
    for (std::size_t cand = 0; cand <= 1; ++cand) {
        std::size_t hits = 0;
        for (const std::vector<std::string>& r : probe) {
            const std::size_t idx = barcodeCol + cand;
            if (idx < r.size() && looksLikeTcgaBarcode(r[idx])) ++hits;
        }
        if (hits > bestHits) { bestHits = hits; offset = cand; }
    }
    if (bestHits == 0) {
        error = "no TCGA patient barcodes found in " + path +
                " (bcr_patient_barcode is column " +
                std::to_string(barcodeCol + 1) + " of the header)";
        return false;
    }
    stats.columnOffset = offset;
    if (offset != 0) {
        warnings.push_back(label + ": data rows carry an unnamed leading row-name"
                           " column, so header columns were shifted by " +
                           std::to_string(offset));
    }

    // Which requested features live in this file, and at which data-row indices.
    std::vector<std::pair<std::string, std::vector<std::size_t>>> wanted;
    {
        std::unordered_map<std::string, std::vector<std::size_t>> byName;
        std::unordered_map<std::string, std::vector<std::size_t>> byLowerName;
        for (std::size_t i = 0; i < cols.size(); ++i) {
            byName[cols[i]].push_back(i + offset);
            byLowerName[toLower(cols[i])].push_back(i + offset);
        }
        for (const std::string& f : features) {
            auto it = byName.find(f);
            if (it != byName.end()) {
                wanted.emplace_back(f, it->second);
                featureFiles[f].insert(label);
                continue;
            }
            auto lit = byLowerName.find(toLower(f));
            if (lit != byLowerName.end()) {
                wanted.emplace_back(f, lit->second);
                featureFiles[f].insert(label);
                warnings.push_back("feature \"" + f + "\" matched column \"" +
                                   cols[lit->second.front() - offset] + "\" in " +
                                   label + " by case-insensitive comparison");
            }
        }
    }

    const std::size_t barcodeIdx = barcodeCol + offset;

    auto consume = [&](const std::vector<std::string>& f) {
        if (barcodeIdx >= f.size()) return;
        const std::string bc = f[barcodeIdx];
        if (!looksLikeTcgaBarcode(bc)) return;   // descriptive header row
        ++stats.dataRows;

        const std::string patient = patientBarcode(bc);
        if (!cohort.count(patient)) return;      // no RNA-seq data for this patient
        ++stats.cohortRows;

        auto pit = out.find(patient);
        if (pit == out.end()) {
            PatientRecord rec;
            rec.barcode = patient;
            rec.participant = participantCode(patient);
            pit = out.emplace(patient, std::move(rec)).first;
        }
        for (const auto& w : wanted) {
            for (std::size_t idx : w.second) {
                if (idx >= f.size()) continue;
                if (isMissing(f[idx], bracketedAsValue)) continue;
                pit->second.add(w.first, trim(f[idx]));
            }
        }
    };

    for (const std::vector<std::string>& r : probe) consume(r);
    while (readLine(in, line)) {
        if (trim(line).empty()) continue;
        consume(parseDelimited(line, delim));
    }
    return true;
}

// --------------------------------------------------------------------------
// Output
// --------------------------------------------------------------------------

std::string joinValues(const std::vector<std::string>& v, const std::string& sep) {
    std::string out;
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) out += sep;
        out += v[i];
    }
    return out;
}

void writeMatrix(std::ostream& os, const std::vector<const PatientRecord*>& sel,
                 const std::vector<std::string>& features, const Options& opt,
                 bool aligned) {
    std::vector<std::vector<std::string>> table;   // row-major, cell [0][0] is a label

    std::vector<std::string> row;
    row.push_back("patient_barcode");
    for (const PatientRecord* p : sel) row.push_back(p->barcode);
    table.push_back(row);

    row.clear();
    row.push_back("patient_id");
    for (const PatientRecord* p : sel) row.push_back(p->participant);
    table.push_back(row);

    for (const std::string& f : features) {
        row.clear();
        row.push_back(sanitizeAscii(f));
        for (const PatientRecord* p : sel) {
            auto it = p->values.find(f);
            row.push_back(it == p->values.end() ? std::string()
                                                : sanitizeAscii(joinValues(it->second, opt.multiSep)));
        }
        table.push_back(row);
    }

    if (!aligned) {
        for (const std::vector<std::string>& r : table) {
            for (std::size_t i = 0; i < r.size(); ++i) {
                if (i) os << '\t';
                os << r[i];
            }
            os << '\n';
        }
        return;
    }

    std::size_t ncol = 0;
    for (const std::vector<std::string>& r : table) ncol = std::max(ncol, r.size());
    std::vector<std::size_t> width(ncol, 0);
    for (const std::vector<std::string>& r : table)
        for (std::size_t i = 0; i < r.size(); ++i) width[i] = std::max(width[i], r[i].size());

    for (const std::vector<std::string>& r : table) {
        std::string out;
        for (std::size_t i = 0; i < ncol; ++i) {
            const std::string cell = i < r.size() ? r[i] : std::string();
            out += cell;
            if (i + 1 < ncol) out += std::string(width[i] - cell.size() + 2, ' ');
        }
        while (!out.empty() && out.back() == ' ') out.pop_back();
        os << out << '\n';
    }
}

void writeLong(std::ostream& os, const std::vector<const PatientRecord*>& sel,
               const std::vector<std::string>& features) {
    os << "patient_barcode\tpatient_id\tfeature\tvalue\n";
    for (const PatientRecord* p : sel) {
        for (const std::string& f : features) {
            auto it = p->values.find(f);
            if (it == p->values.end()) continue;
            for (const std::string& v : it->second) {
                os << p->barcode << '\t' << p->participant << '\t'
                   << sanitizeAscii(f) << '\t' << sanitizeAscii(v) << '\n';
            }
        }
    }
}

void writeList(std::ostream& os, const std::vector<const PatientRecord*>& sel) {
    os << "patient_barcode\tpatient_id\n";
    for (const PatientRecord* p : sel) os << p->barcode << '\t' << p->participant << '\n';
}

// --------------------------------------------------------------------------
// Command line
// --------------------------------------------------------------------------

void usage(std::ostream& os) {
    os <<
"Usage: " << kProgram << " --input FILE [--output FILE] [options]\n"
"\n"
"Selects TCGA-GBM patients that (a) appear in the RNA-seq expression matrix\n"
"and (b) have a value for every clinical feature named in the input file,\n"
"then reports those values.\n"
"\n"
"Required:\n"
"  -i, --input FILE       list of clinical feature names, one per line\n"
"\n"
"Output:\n"
"  -o, --output FILE      write results here (default: standard output)\n"
"  -f, --format FORMAT    matrix (default) | aligned | long | list\n"
"      --multi-sep STR    separator for multiple values in one cell (default \"; \")\n"
"\n"
"Input data:\n"
"  -d, --data-dir DIR     directory holding the four data files (default \".\")\n"
"      --rnaseq FILE      override GBM_RNAseqdata_HTSEQ_FKPM.harmonized.txt\n"
"      --patient FILE     override clinical_patient_GBM.txt\n"
"      --followup FILE    override clinical_followup_GBM.txt\n"
"      --drug FILE        override clinical_drug_GBM.txt\n"
"\n"
"Behaviour:\n"
"      --bracketed-as-value   count [Not Available] and friends as real values\n"
"  -q, --quiet            suppress the progress summary on standard error\n"
"  -h, --help             show this help\n"
"  -V, --version          show the version\n";
}

bool takeValue(int argc, char** argv, int& i, const std::string& inlineVal,
               bool hasInline, const char* flag, std::string& dest) {
    if (hasInline) { dest = inlineVal; return true; }
    if (i + 1 >= argc) {
        std::cerr << kProgram << ": missing value for " << flag << "\n";
        return false;
    }
    dest = argv[++i];
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    Options opt;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        std::string inlineVal;
        bool hasInline = false;
        const std::size_t eq = arg.find('=');
        if (arg.rfind("--", 0) == 0 && eq != std::string::npos) {
            inlineVal = arg.substr(eq + 1);
            arg = arg.substr(0, eq);
            hasInline = true;
        }

        bool ok = true;
        if (arg == "-h" || arg == "--help") { usage(std::cout); return 0; }
        else if (arg == "-V" || arg == "--version") { std::cout << kProgram << " " << kVersion << "\n"; return 0; }
        else if (arg == "-i" || arg == "--input")    ok = takeValue(argc, argv, i, inlineVal, hasInline, "--input", opt.inputPath);
        else if (arg == "-o" || arg == "--output")   ok = takeValue(argc, argv, i, inlineVal, hasInline, "--output", opt.outputPath);
        else if (arg == "-d" || arg == "--data-dir") ok = takeValue(argc, argv, i, inlineVal, hasInline, "--data-dir", opt.dataDir);
        else if (arg == "-f" || arg == "--format")   ok = takeValue(argc, argv, i, inlineVal, hasInline, "--format", opt.format);
        else if (arg == "--multi-sep")               ok = takeValue(argc, argv, i, inlineVal, hasInline, "--multi-sep", opt.multiSep);
        else if (arg == "--rnaseq")                  ok = takeValue(argc, argv, i, inlineVal, hasInline, "--rnaseq", opt.rnaseqPath);
        else if (arg == "--patient")                 ok = takeValue(argc, argv, i, inlineVal, hasInline, "--patient", opt.patientPath);
        else if (arg == "--followup")                ok = takeValue(argc, argv, i, inlineVal, hasInline, "--followup", opt.followupPath);
        else if (arg == "--drug")                    ok = takeValue(argc, argv, i, inlineVal, hasInline, "--drug", opt.drugPath);
        else if (arg == "--bracketed-as-value")      opt.bracketedAsValue = true;
        else if (arg == "-q" || arg == "--quiet")    opt.quiet = true;
        else {
            std::cerr << kProgram << ": unknown option '" << argv[i] << "'\n\n";
            usage(std::cerr);
            return 2;
        }
        if (!ok) return 2;
    }

    if (opt.inputPath.empty()) {
        std::cerr << kProgram << ": --input is required\n\n";
        usage(std::cerr);
        return 2;
    }
    if (opt.format != "matrix" && opt.format != "aligned" &&
        opt.format != "long" && opt.format != "list") {
        std::cerr << kProgram << ": unknown --format '" << opt.format
                  << "' (expected matrix, aligned, long or list)\n";
        return 2;
    }

    if (opt.rnaseqPath.empty())
        opt.rnaseqPath = joinPath(opt.dataDir, "GBM_RNAseqdata_HTSEQ_FKPM.harmonized.txt");
    if (opt.patientPath.empty())
        opt.patientPath = joinPath(opt.dataDir, "clinical_patient_GBM.txt");
    if (opt.followupPath.empty())
        opt.followupPath = joinPath(opt.dataDir, "clinical_followup_GBM.txt");
    if (opt.drugPath.empty())
        opt.drugPath = joinPath(opt.dataDir, "clinical_drug_GBM.txt");

    std::string error;

    std::vector<std::string> features;
    if (!readFeatureList(opt.inputPath, features, error)) {
        std::cerr << kProgram << ": " << error << "\n";
        return 1;
    }

    std::set<std::string> cohort;
    std::size_t sampleCount = 0;
    char rnaseqDelim = '\t';
    if (!readRnaSeqPatients(opt.rnaseqPath, cohort, sampleCount, rnaseqDelim, error)) {
        std::cerr << kProgram << ": " << error << "\n";
        return 1;
    }

    std::map<std::string, PatientRecord> patients;
    std::map<std::string, std::set<std::string>> featureFiles;
    std::vector<std::string> warnings;

    const std::string clinicalFiles[3] = { opt.patientPath, opt.followupPath, opt.drugPath };
    const std::string clinicalLabels[3] = { "clinical_patient", "clinical_followup", "clinical_drug" };
    ClinicalStats stats[3];
    for (int k = 0; k < 3; ++k) {
        if (!readClinicalFile(clinicalFiles[k], clinicalLabels[k], features, cohort,
                              opt.bracketedAsValue, patients, featureFiles, stats[k],
                              warnings, error)) {
            std::cerr << kProgram << ": " << error << "\n";
            return 1;
        }
    }

    for (const std::string& f : features) {
        if (!featureFiles.count(f)) {
            warnings.push_back("feature \"" + f + "\" is not a column of any clinical file"
                               " -- no patient can satisfy it, so the result will be empty");
        }
    }

    // A patient is selected when every requested feature has at least one value.
    std::vector<const PatientRecord*> selected;
    for (const auto& kv : patients) {
        bool complete = true;
        for (const std::string& f : features) {
            auto it = kv.second.values.find(f);
            if (it == kv.second.values.end() || it->second.empty()) { complete = false; break; }
        }
        if (complete) selected.push_back(&kv.second);
    }

    std::ofstream fileOut;
    if (!opt.outputPath.empty()) {
        fileOut.open(opt.outputPath);
        if (!fileOut) {
            std::cerr << kProgram << ": cannot write output file: " << opt.outputPath << "\n";
            return 1;
        }
    }
    std::ostream& os = opt.outputPath.empty() ? std::cout : fileOut;

    if (opt.format == "matrix")       writeMatrix(os, selected, features, opt, false);
    else if (opt.format == "aligned") writeMatrix(os, selected, features, opt, true);
    else if (opt.format == "long")    writeLong(os, selected, features);
    else                              writeList(os, selected);

    os.flush();
    if (!os) {
        std::cerr << kProgram << ": error while writing output\n";
        return 1;
    }

    for (const std::string& w : warnings) std::cerr << kProgram << ": warning: " << w << "\n";

    if (!opt.quiet) {
        auto delimName = [](char d) { return d == ',' ? "comma" : "tab"; };
        std::cerr << "--- " << kProgram << " summary ---\n"
                  << "features requested      : " << features.size() << "\n"
                  << "RNA-seq samples         : " << sampleCount
                  << "  (" << delimName(rnaseqDelim) << "-separated)\n"
                  << "RNA-seq patients        : " << cohort.size() << "\n";
        for (int k = 0; k < 3; ++k) {
            std::cerr << clinicalLabels[k] << std::string(24 - clinicalLabels[k].size(), ' ')
                      << ": " << stats[k].dataRows << " rows, "
                      << stats[k].cohortRows << " in cohort  ("
                      << delimName(stats[k].delimiter) << "-separated, column shift "
                      << stats[k].columnOffset << ")\n";
        }
        std::cerr << "cohort patients with any clinical record : " << patients.size() << "\n";
        std::cerr << "-- coverage of each requested feature --\n";
        for (const std::string& f : features) {
            std::size_t n = 0;
            for (const auto& kv : patients) {
                auto it = kv.second.values.find(f);
                if (it != kv.second.values.end() && !it->second.empty()) ++n;
            }
            std::string where = "NOT FOUND";
            auto fit = featureFiles.find(f);
            if (fit != featureFiles.end()) {
                where.clear();
                for (const std::string& l : fit->second) {
                    if (!where.empty()) where += "+";
                    where += l;
                }
            }
            std::cerr << "  " << f << std::string(f.size() < 40 ? 40 - f.size() : 1, ' ')
                      << n << " patients  [" << where << "]\n";
        }
        std::cerr << "patients satisfying all features         : " << selected.size() << "\n";
    }
    return 0;
}
