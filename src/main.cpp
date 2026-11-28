#include "qkd/cellular.hpp"
#include "qkd/selected113.hpp"
#include "qkd/metrics.hpp"
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
struct Settings {
    bool selected113 = false;
    int n = 1280;
    double rate = 0.125;
    int variant = 113;
    int rounds = 2;
    std::uint64_t seed = 0x13198A2E03707344ULL;
    std::string sequence = "lambda,theta,pi,theta";
    std::string distances; // empty means the default global theta stage numbering
    qkd::MetricsOptions metrics;
    std::string nist_path;
    int nist_sequences = 10;
};

std::string trim(const std::string& s) {
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return "";
    const auto last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}
std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}
std::vector<std::string> split(const std::string& text) {
    if (trim(text).empty()) throw std::invalid_argument("Empty comma-separated value");
    std::vector<std::string> pieces;
    std::size_t start = 0;
    while (start <= text.size()) {
        const std::size_t end = text.find(',', start);
        const std::string token = trim(text.substr(start, end == std::string::npos ? end : end - start));
        if (token.empty()) throw std::invalid_argument("Empty item in comma-separated list");
        pieces.push_back(token);
        if (end == std::string::npos) break;
        start = end + 1;
    }
    return pieces;
}
long long parse_int(const std::string& s, const std::string& label) {
    const std::string value = trim(s);
    std::size_t used = 0;
    long long x = 0;
    try { x = std::stoll(value, &used, 10); }
    catch (...) { throw std::invalid_argument("Invalid integer for " + label + ": " + value); }
    if (used != value.size()) throw std::invalid_argument("Invalid integer for " + label + ": " + value);
    return x;
}
int parse_int32(const std::string& s, const std::string& label) {
    const long long n = parse_int(s, label);
    if (n < std::numeric_limits<int>::min() || n > std::numeric_limits<int>::max())
        throw std::out_of_range(label + " is outside the int range");
    return static_cast<int>(n);
}
double parse_double(const std::string& s, const std::string& label) {
    const std::string value = trim(s);
    std::size_t used = 0;
    double x = 0;
    try { x = std::stod(value, &used); }
    catch (...) { throw std::invalid_argument("Invalid decimal for " + label + ": " + value); }
    if (used != value.size() || !(x > 0.0 && x <= 1.0))
        throw std::invalid_argument(label + " must be a decimal in (0, 1]");
    return x;
}
std::uint64_t parse_uint64(const std::string& s, const std::string& label) {
    const std::string value = trim(s);
    if (value.empty() || value.front() == '-') throw std::invalid_argument("Invalid unsigned " + label);
    std::size_t used = 0;
    unsigned long long x = 0;
    try { x = std::stoull(value, &used, 0); }
    catch (...) { throw std::invalid_argument("Invalid unsigned " + label); }
    if (used != value.size()) throw std::invalid_argument("Invalid unsigned " + label);
    return static_cast<std::uint64_t>(x);
}

std::vector<qkd::Primitive> parse_round(const std::string& sequence) {
    std::vector<qkd::Primitive> ops;
    for (auto token : split(lower(sequence))) {
        if (token == "lambda" || token == "l") ops.push_back(qkd::Primitive::Lambda);
        else if (token == "pi" || token == "p") ops.push_back(qkd::Primitive::Pi);
        else if (token == "theta" || token == "b") ops.push_back(qkd::Primitive::Theta);
        else if (token.rfind("theta:", 0) == 0 || token.rfind("b:", 0) == 0) {
            const auto colon = token.find(':');
            const int count = parse_int32(token.substr(colon + 1), "theta stages");
            if (count < 1 || count > 256) throw std::invalid_argument("Theta repeat must be 1..256");
            ops.insert(ops.end(), static_cast<std::size_t>(count), qkd::Primitive::Theta);
        } else {
            throw std::invalid_argument("Unknown primitive '" + token + "'. Use lambda,pi,theta:K");
        }
        if (ops.size() > 1024) throw std::invalid_argument("Too many primitives in a round");
    }
    return ops;
}
std::vector<int> parse_exponents(const std::string& text) {
    if (trim(text).empty() || lower(trim(text)) == "auto") return {};
    std::vector<int> exps;
    for (const auto& x : split(text)) exps.push_back(parse_int32(x, "distance exponent"));
    return exps;
}

class Recipe final : public qkd::Processor {
public:
    Recipe(const qkd::Cellular& ca, const std::vector<qkd::Primitive>& ops,
           const std::vector<int>& exps) : ca_(ca), ops_(ops), exps_(exps) {}
    int input_bits() const override { return ca_.input_bits(); }
    int output_bits() const override { return ca_.output_bits(); }
    std::string name() const override { return "CA-custom-recipe"; }
    qkd::Bits process(const qkd::Bits& x) const override { return ca_.process_recipe(x, ops_, exps_); }
private:
    const qkd::Cellular& ca_;
    const std::vector<qkd::Primitive>& ops_;
    const std::vector<int>& exps_;
};

struct Prepared {
    qkd::Cellular ca;
    std::vector<qkd::Primitive> ops;
    std::vector<int> exps;
    int theta_count;
    explicit Prepared(const Settings& cfg) : ca({cfg.n, cfg.rate, cfg.variant, cfg.seed}) {
        if (cfg.selected113) {
            if (cfg.variant != 113 || cfg.rounds != 2)
                throw std::invalid_argument("selected113 requires --variant 113 and --T 2");
            auto plan = qkd::skip_small_113_schedule(ca.distance_levels());
            ops = std::move(plan.operations);
            exps = std::move(plan.distance_exponents);
            theta_count = static_cast<int>(exps.size());
            return;
        }
        if (cfg.rounds < 1 || cfg.rounds > 100) throw std::invalid_argument("T must be 1..100");
        const auto round = parse_round(cfg.sequence);
        if (round.size() * static_cast<std::size_t>(cfg.rounds) > 8192)
            throw std::invalid_argument("Recipe exceeds the 8192 primitive safety limit");
        for (int t = 0; t < cfg.rounds; ++t) ops.insert(ops.end(), round.begin(), round.end());
        theta_count = static_cast<int>(std::count(ops.begin(), ops.end(), qkd::Primitive::Theta));
        exps = parse_exponents(cfg.distances);
        if (!exps.empty() && static_cast<int>(exps.size()) != theta_count)
            throw std::invalid_argument("Distance exponent count must equal total theta stages");
        for (const int exp : exps)
            if (exp < 0 || exp >= ca.distance_levels())
                throw std::invalid_argument("Distance exponent must be 0.." +
                                            std::to_string(ca.distance_levels() - 1));
    }
};

void show_settings(const Settings& cfg) {
    Prepared p(cfg);
    std::cout << "\n--- Current configuration ---\n"
              << "Frame N: " << cfg.n << " bits; output: " << p.ca.output_bits() << " bits\n"
              << "Variant: " << cfg.variant << "; compression rate: " << cfg.rate << "\n";
    if (cfg.selected113) {
        std::cout << "Preset: selected113 (T=2, SKIP_SMALL)\n";
        int round = 0;
        for (auto op : p.ops) {
            if (op == qkd::Primitive::Lambda) std::cout << "\nRound " << ++round << ": Lambda";
            else std::cout << (op == qkd::Primitive::Pi ? " Pi" : " Theta");
        }
        std::cout << "\nDistance exponents:";
        for (int exp : p.exps) std::cout << ' ' << exp;
        std::cout << '\n';
    } else {
        std::cout << "T: " << cfg.rounds << "; round: " << cfg.sequence << "\n"
                  << "Distance exponents: " << (cfg.distances.empty() ? "automatic; global stage counter" : cfg.distances) << "\n";
    }
    std::cout << "Theta: " << p.theta_count << " stages total; sequential operations: "
              << p.ops.size() + 1 << " (final Gamma included)\n"
              << "SAC trials: " << cfg.metrics.sac_trials << "; BIC trials: " << cfg.metrics.bic_trials
              << "; BUC trials: " << cfg.metrics.buc_trials
              << "; timing repetitions: " << cfg.metrics.time_reps << " (0 = disabled)\n";
}
void run_diagnostics(const Settings& cfg) {
    Prepared p(cfg);
    Recipe recipe(p.ca, p.ops, p.exps);
    std::cout << "\nRunning diagnostics for N=" << cfg.n << ", variant=" << cfg.variant
              << ", T=" << cfg.rounds << ", Theta_total=" << p.theta_count
              << ", sequential_ops=" << p.ops.size() + 1 << "\n";
    const auto r = qkd::evaluate(recipe, cfg.metrics);
    std::cout << std::setprecision(8);
    if (cfg.metrics.sac_trials) std::cout << "SAC_like_percent=" << r.sac_percent << "\n";
    else std::cout << "SAC_like_percent=skipped\n";
    if (cfg.metrics.bic_trials) std::cout << "BIC_shift_rho=" << r.bic_mean_abs_rho << "\n";
    else std::cout << "BIC_shift_rho=skipped\n";
    if (cfg.metrics.buc_trials) std::cout << "BUC_chi2_df=" << r.buc_chi2_per_df << "\n";
    else std::cout << "BUC_chi2_df=skipped\n";
    if (cfg.metrics.time_reps) std::cout << "median_ms=" << r.median_ms << "\n";
    else std::cout << "median_ms=skipped\n";
    std::cout << "Diagnostics only: these scores are not NIST STS or a security proof.\n";
}
void export_nist(const Settings& cfg, const std::string& path, int sequences) {
    Prepared p(cfg);
    Recipe recipe(p.ca, p.ops, p.exps);
    qkd::export_nist_stream(recipe, path, sequences, cfg.metrics.seed);
    std::cout << "Exported " << sequences << " byte-packed output sequences to " << path << "\n"
              << "This is an input file for an EXTERNAL NIST STS runner, not a completed NIST test.\n";
}

std::string ask(const std::string& title, const std::string& current) {
    std::cout << title << " [" << current << "]: " << std::flush;
    std::string line;
    if (!std::getline(std::cin, line)) throw std::runtime_error("Input stream closed");
    line = trim(line);
    return line.empty() ? current : line;
}
void update_parameters(Settings& cfg) {
    Settings next = cfg;
    next.n = parse_int32(ask("Input frame size in bits N", std::to_string(next.n)), "N");
    next.rate = parse_double(ask("Compression rate (e.g. 0.125 or 0.425)", std::to_string(next.rate)), "rate");
    if (!next.selected113) {
        next.variant = parse_int32(ask("CA variant (113 or 123)", std::to_string(next.variant)), "variant");
        next.rounds = parse_int32(ask("Round count T", std::to_string(next.rounds)), "T");
    }
    next.seed = parse_uint64(ask("Initialization seed (decimal or 0x...)", std::to_string(next.seed)), "seed");
    (void)Prepared(next);
    cfg = next;
}
void update_recipe(Settings& cfg) {
    if (cfg.selected113) throw std::invalid_argument("Select custom in menu 9 to edit the sequence");
    Settings next = cfg;
    std::cout << "Enter comma-separated primitives, e.g. lambda,theta:3,pi,theta:2\n"
              << "L=lambda, P=pi, B=theta. One Gamma is always applied at the end.\n";
    next.sequence = ask("Primitives in ONE round", cfg.sequence);
    (void)Prepared(next);
    cfg = next;
}
void update_trials(Settings& cfg) {
    Settings next = cfg;
    std::cout << "Set 0 to disable any test. Counts > 0 enable it.\n";
    next.metrics.sac_trials = parse_int32(ask("SAC-like trials", std::to_string(next.metrics.sac_trials)), "SAC");
    next.metrics.bic_trials = parse_int32(ask("BIC-like trials", std::to_string(next.metrics.bic_trials)), "BIC");
    next.metrics.buc_trials = parse_int32(ask("BUC-like trials", std::to_string(next.metrics.buc_trials)), "BUC");
    next.metrics.time_reps = parse_int32(ask("Timing repetitions", std::to_string(next.metrics.time_reps)), "reps");
    for (int x : {next.metrics.sac_trials, next.metrics.bic_trials, next.metrics.buc_trials, next.metrics.time_reps})
        if (x < 0 || x > 1000000) throw std::invalid_argument("Trial counts must be 0..1000000");
    if (next.metrics.sac_trials == 0 && next.metrics.bic_trials == 0 &&
        next.metrics.buc_trials == 0 && next.metrics.time_reps == 0)
        throw std::invalid_argument("Select at least one test");
    cfg = next;
}
void update_distances(Settings& cfg) {
    if (cfg.selected113) throw std::invalid_argument("Select custom in menu 9 to edit distances");
    std::cout << "Exponents 0,1,2,... mean distances 1,2,4,... rows.\n"
              << "Enter AUTO to restore the default global stage schedule.\n";
    Settings next = cfg;
    const std::string current = next.distances.empty() ? "AUTO" : next.distances;
    next.distances = ask("Distance exponents in global theta execution order", current);
    if (lower(next.distances) == "auto") next.distances.clear();
    (void)Prepared(next);
    cfg = next;
}
void print_help() {
    std::cout << "QKD PA constructor (C++17)\n"
              << "With no arguments: interactive menu. With arguments: run the specified recipe once.\n"
              << "Options:\n"
              << "  --menu                       Interactive menu\n"
              << "  --preset custom|selected113  Custom recipe (default), or 113/T=2/SKIP_SMALL/split Pi\n"
              << "  --n 40960                    Input bit count (N=40*power of 2)\n"
              << "  --rate 0.125                 Output ratio (40-column approximation)\n"
              << "  --variant 113|123            Row shift rule\n"
              << "  --T 2                        Number of rounds\n"
              << "  --sequence lambda,theta:2,pi,theta:3\n"
              << "  --distance-exponents 0,4,1,3,...    Optional explicit global Theta schedule\n"
              << "  --seed 12345                 Initialization seed\n"
              << "  --sac 500 --bic 400 --buc 400 --reps 10   Set 0 to skip any metric\n"
              << "  --export-nist output.bin --sequences 100    External NIST STS input export\n"
              << "  --help                       Show this message\n";
}
void menu(Settings& cfg) {
    Settings saved_custom = cfg;
    for (;;) {
        std::cout << "\n========== QKD PA CONSTRUCTOR ==========\n"
                  << "1. Input frame, variant, rate, T, seed\n"
                  << "2. Primitive sequence and order\n"
                  << "3. Choose SAC / BIC / BUC / timing tests\n"
                  << "4. Theta distance schedule\n"
                  << "5. Show current configuration\n"
                  << "6. Run diagnostics\n"
                  << "7. Export output stream for external NIST STS\n"
                  << "8. Command-line help\n"
                  << "9. Select custom recipe or selected113 preset\n"
                  << "0. Exit\nChoice: " << std::flush;
        std::string choice;
        if (!std::getline(std::cin, choice)) break;
        try {
            const int n = parse_int32(choice, "menu choice");
            switch (n) {
                case 0: return;
                case 1: update_parameters(cfg); break;
                case 2: update_recipe(cfg); break;
                case 3: update_trials(cfg); break;
                case 4: update_distances(cfg); break;
                case 5: show_settings(cfg); break;
                case 6: run_diagnostics(cfg); break;
                case 7: {
                    const std::string path = ask("Output filename", "nist_output.bin");
                    const int count = parse_int32(ask("Sequence count", "10"), "sequences");
                    export_nist(cfg, path, count);
                    break;
                }
                case 8: print_help(); break;
                case 9: {
                    Settings next = cfg;
                    const auto preset = lower(ask("Preset (custom or selected113)", cfg.selected113 ? "selected113" : "custom"));
                    if (preset != "custom" && preset != "selected113") throw std::invalid_argument("Unknown preset");
                    next.selected113 = preset == "selected113";
                    if (next.selected113 == cfg.selected113) break;
                    if (!next.selected113) { cfg = saved_custom; break; }
                    next.rounds = 2;
                    next.variant = 113;
                    (void)Prepared(next);
                    saved_custom = cfg;
                    cfg = next;
                    break;
                }
                default: std::cout << "Unknown menu choice.\n";
            }
        } catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() << "\nPrevious settings are preserved.\n";
        }
    }
}
void parse_cli(Settings& cfg, int argc, char** argv) {
    bool explicit_recipe = false;
    for (int i = 1; i < argc; ++i) {
        const std::string key = argv[i];
        if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + key);
        const std::string value = argv[++i];
        if (key == "--sequence" || key == "--distance-exponents") explicit_recipe = true;
        if (key == "--preset") {
            if (value != "custom" && value != "selected113") throw std::invalid_argument("Unknown preset " + value);
            cfg.selected113 = value == "selected113";
        }
        else if (key == "--n") cfg.n = parse_int32(value, "N");
        else if (key == "--rate") cfg.rate = parse_double(value, "rate");
        else if (key == "--variant") cfg.variant = parse_int32(value, "variant");
        else if (key == "--T") cfg.rounds = parse_int32(value, "T");
        else if (key == "--sequence") cfg.sequence = value;
        else if (key == "--distance-exponents") cfg.distances = lower(value) == "auto" ? "" : value;
        else if (key == "--seed") cfg.seed = parse_uint64(value, "seed");
        else if (key == "--sac") cfg.metrics.sac_trials = parse_int32(value, "SAC");
        else if (key == "--bic") cfg.metrics.bic_trials = parse_int32(value, "BIC");
        else if (key == "--buc") cfg.metrics.buc_trials = parse_int32(value, "BUC");
        else if (key == "--reps") cfg.metrics.time_reps = parse_int32(value, "reps");
        else if (key == "--metric-seed") cfg.metrics.seed = parse_uint64(value, "metric seed");
        else if (key == "--export-nist") cfg.nist_path = value;
        else if (key == "--sequences") cfg.nist_sequences = parse_int32(value, "sequences");
        else throw std::invalid_argument("Unknown option " + key);
    }
    if (cfg.selected113 && explicit_recipe)
        throw std::invalid_argument("selected113 defines its own sequence and distance exponents");
}
} // namespace

int main(int argc, char** argv) {
    try {
        Settings cfg;
        if (argc == 1 || (argc == 2 && std::string(argv[1]) == "--menu")) menu(cfg);
        else if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) print_help();
        else {
            parse_cli(cfg, argc, argv);
            show_settings(cfg);
            run_diagnostics(cfg);
            if (!cfg.nist_path.empty()) export_nist(cfg, cfg.nist_path, cfg.nist_sequences);
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
