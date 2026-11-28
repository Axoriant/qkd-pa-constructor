#include "qkd/cellular.hpp"
#include "qkd/windows_console.hpp"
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
    if (trim(text).empty()) throw std::invalid_argument("Введите значения через запятую");
    std::vector<std::string> pieces;
    std::size_t start = 0;
    while (start <= text.size()) {
        const std::size_t end = text.find(',', start);
        const std::string token = trim(text.substr(start, end == std::string::npos ? end : end - start));
        if (token.empty()) throw std::invalid_argument("Между запятыми пропущено значение");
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
    catch (...) { throw std::invalid_argument("Ожидалось целое число для параметра " + label + ": " + value); }
    if (used != value.size()) throw std::invalid_argument("Ожидалось целое число для параметра " + label + ": " + value);
    return x;
}
int parse_int32(const std::string& s, const std::string& label) {
    const long long n = parse_int(s, label);
    if (n < std::numeric_limits<int>::min() || n > std::numeric_limits<int>::max())
        throw std::out_of_range(label + " выходит за диапазон типа int");
    return static_cast<int>(n);
}
double parse_double(const std::string& s, const std::string& label) {
    std::string value = trim(s);
    std::replace(value.begin(), value.end(), ',', '.');
    std::size_t used = 0;
    double x = 0;
    try { x = std::stod(value, &used); }
    catch (...) { throw std::invalid_argument("Ожидалось десятичное число для параметра " + label + ": " + value); }
    if (used != value.size() || !(x > 0.0 && x <= 1.0))
        throw std::invalid_argument(label + " должен быть больше 0 и не больше 1");
    return x;
}
std::uint64_t parse_uint64(const std::string& s, const std::string& label) {
    const std::string value = trim(s);
    if (value.empty() || value.front() == '-') throw std::invalid_argument("Ожидалось целое неотрицательное число для параметра " + label);
    std::size_t used = 0;
    unsigned long long x = 0;
    try { x = std::stoull(value, &used, 0); }
    catch (...) { throw std::invalid_argument("Ожидалось целое неотрицательное число для параметра " + label); }
    if (used != value.size()) throw std::invalid_argument("Ожидалось целое неотрицательное число для параметра " + label);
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
            const int count = parse_int32(token.substr(colon + 1), "число этапов Θ");
            if (count < 1 || count > 256) throw std::invalid_argument("Число повторений Θ должно быть от 1 до 256");
            ops.insert(ops.end(), static_cast<std::size_t>(count), qkd::Primitive::Theta);
        } else {
            throw std::invalid_argument("Неизвестный примитив «" + token + "». Введите lambda, pi или theta:K");
        }
        if (ops.size() > 1024) throw std::invalid_argument("В одном раунде допускается до 1024 примитивов");
    }
    return ops;
}
std::vector<int> parse_exponents(const std::string& text) {
    if (trim(text).empty() || lower(trim(text)) == "auto") return {};
    std::vector<int> exps;
    for (const auto& x : split(text)) exps.push_back(parse_int32(x, "показатель расстояния"));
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
                throw std::invalid_argument("Для selected113 укажите --variant 113 и --T 2");
            auto plan = qkd::skip_small_113_schedule(ca.distance_levels());
            ops = std::move(plan.operations);
            exps = std::move(plan.distance_exponents);
            theta_count = static_cast<int>(exps.size());
            return;
        }
        if (cfg.rounds < 1 || cfg.rounds > 100) throw std::invalid_argument("Число раундов T должно быть от 1 до 100");
        const auto round = parse_round(cfg.sequence);
        if (round.size() * static_cast<std::size_t>(cfg.rounds) > 8192)
            throw std::invalid_argument("Композиция превышает предел в 8192 операции");
        for (int t = 0; t < cfg.rounds; ++t) ops.insert(ops.end(), round.begin(), round.end());
        theta_count = static_cast<int>(std::count(ops.begin(), ops.end(), qkd::Primitive::Theta));
        exps = parse_exponents(cfg.distances);
        if (!exps.empty() && static_cast<int>(exps.size()) != theta_count)
            throw std::invalid_argument("Число показателей расстояний должно совпадать с общим числом этапов Θ");
        for (const int exp : exps)
            if (exp < 0 || exp >= ca.distance_levels())
                throw std::invalid_argument("Показатель расстояния должен быть от 0 до " +
                                            std::to_string(ca.distance_levels() - 1));
    }
};

void show_settings(const Settings& cfg) {
    Prepared p(cfg);
    std::cout << "\n--- Текущая конфигурация ---\n"
              << "Размер кадра N: " << cfg.n << " бит, длина выхода: " << p.ca.output_bits() << " бит\n"
              << "Вариант: " << cfg.variant << ", коэффициент сжатия: " << cfg.rate << "\n";
    if (cfg.selected113) {
        std::cout << "Готовая конфигурация: selected113 (T=2, SKIP_SMALL)\n";
        int round = 0;
        for (auto op : p.ops) {
            if (op == qkd::Primitive::Lambda) std::cout << "\nРаунд " << ++round << ": Λ";
            else std::cout << (op == qkd::Primitive::Pi ? " Π" : " Θ");
        }
        std::cout << "\nПоказатели расстояний:";
        for (int exp : p.exps) std::cout << ' ' << exp;
        std::cout << '\n';
    } else {
        std::cout << "T: " << cfg.rounds << ", операции раунда: " << cfg.sequence << "\n"
                  << "Показатели расстояний: " << (cfg.distances.empty() ? "автоматически по сквозному номеру этапа" : cfg.distances) << "\n";
    }
    std::cout << "Этапов Θ: " << p.theta_count << ", последовательных операций: "
              << p.ops.size() + 1 << " (с учётом финального сжатия Γ)\n"
              << "Число испытаний SAC: " << cfg.metrics.sac_trials << ", BIC: " << cfg.metrics.bic_trials
              << ", BUC: " << cfg.metrics.buc_trials
              << ", повторов замера времени: " << cfg.metrics.time_reps << " (0 — пропустить)\n";
}
void run_diagnostics(const Settings& cfg) {
    Prepared p(cfg);
    Recipe recipe(p.ca, p.ops, p.exps);
    std::cout << "\nПроверка конфигурации при N=" << cfg.n << ", вариант=" << cfg.variant
              << ", T=" << cfg.rounds << ", этапов Θ=" << p.theta_count
              << ", последовательных операций=" << p.ops.size() + 1 << "\n";
    const auto r = qkd::evaluate(recipe, cfg.metrics);
    std::cout << std::setprecision(8);
    if (cfg.metrics.sac_trials) std::cout << "SAC_like_percent=" << r.sac_percent << "\n";
    else std::cout << "SAC_like_percent=пропущено\n";
    if (cfg.metrics.bic_trials) std::cout << "BIC_shift_rho=" << r.bic_mean_abs_rho << "\n";
    else std::cout << "BIC_shift_rho=пропущено\n";
    if (cfg.metrics.buc_trials) std::cout << "BUC_chi2_df=" << r.buc_chi2_per_df << "\n";
    else std::cout << "BUC_chi2_df=пропущено\n";
    if (cfg.metrics.time_reps) std::cout << "median_ms=" << r.median_ms << "\n";
    else std::cout << "median_ms=пропущено\n";
    std::cout << "Показатели характеризуют перемешивание. Криптографическая стойкость требует отдельного обоснования.\n";
}
void export_nist(const Settings& cfg, const std::string& path, int sequences) {
    Prepared p(cfg);
    Recipe recipe(p.ca, p.ops, p.exps);
    qkd::export_nist_stream(recipe, path, sequences, cfg.metrics.seed);
    std::cout << "Записано последовательностей: " << sequences << ". Файл: " << path << "\n"
              << "Файл готов для проверки во внешней программе NIST STS.\n";
}

std::string ask(const std::string& title, const std::string& current) {
    std::cout << title << " [" << current << "]: " << std::flush;
    std::string line;
    if (!std::getline(std::cin, line)) throw std::runtime_error("Ввод завершён");
    line = trim(line);
    return line.empty() ? current : line;
}
void update_parameters(Settings& cfg) {
    Settings next = cfg;
    next.n = parse_int32(ask("Размер входного кадра N, бит", std::to_string(next.n)), "N");
    next.rate = parse_double(ask("Коэффициент сжатия (например, 0,125 или 0,425)", std::to_string(next.rate)), "коэффициент сжатия");
    if (!next.selected113) {
        next.variant = parse_int32(ask("Вариант клеточного автомата (113 или 123)", std::to_string(next.variant)), "вариант");
        next.rounds = parse_int32(ask("Число раундов T", std::to_string(next.rounds)), "T");
    }
    next.seed = parse_uint64(ask("Начальное значение генератора (десятичное или с префиксом 0x)", std::to_string(next.seed)), "начальное значение генератора");
    (void)Prepared(next);
    cfg = next;
}
void update_recipe(Settings& cfg) {
    if (cfg.selected113) throw std::invalid_argument("Для изменения порядка примитивов выберите свою композицию в пункте 9");
    Settings next = cfg;
    std::cout << "Введите примитивы через запятую, например lambda,theta:3,pi,theta:2\n"
              << "lambda (L) — локальное правило, pi (P) — сдвиг строк, theta (B) — этап «бабочки». Сжатие Γ выполняется один раз в конце.\n";
    next.sequence = ask("Операции одного раунда", cfg.sequence);
    (void)Prepared(next);
    cfg = next;
}
void update_trials(Settings& cfg) {
    Settings next = cfg;
    std::cout << "Введите число испытаний для каждой проверки. Введите 0, чтобы её пропустить.\n";
    next.metrics.sac_trials = parse_int32(ask("Число испытаний SAC-like", std::to_string(next.metrics.sac_trials)), "SAC");
    next.metrics.bic_trials = parse_int32(ask("Число испытаний BIC-like", std::to_string(next.metrics.bic_trials)), "BIC");
    next.metrics.buc_trials = parse_int32(ask("Число испытаний BUC-like", std::to_string(next.metrics.buc_trials)), "BUC");
    next.metrics.time_reps = parse_int32(ask("Число замеров времени", std::to_string(next.metrics.time_reps)), "число замеров");
    for (int x : {next.metrics.sac_trials, next.metrics.bic_trials, next.metrics.buc_trials, next.metrics.time_reps})
        if (x < 0 || x > 1000000) throw std::invalid_argument("Число испытаний должно быть от 0 до 1000000");
    if (next.metrics.sac_trials == 0 && next.metrics.bic_trials == 0 &&
        next.metrics.buc_trials == 0 && next.metrics.time_reps == 0)
        throw std::invalid_argument("Выберите хотя бы одну проверку или замер времени");
    cfg = next;
}
void update_distances(Settings& cfg) {
    if (cfg.selected113) throw std::invalid_argument("Для изменения расстояний выберите свою композицию в пункте 9");
    std::cout << "Показатели 0, 1, 2 соответствуют расстояниям 1, 2, 4 строки.\n"
              << "Введите AUTO для автоматического выбора расстояний по сквозному номеру этапа.\n";
    Settings next = cfg;
    const std::string current = next.distances.empty() ? "AUTO" : next.distances;
    next.distances = ask("Показатели расстояний в порядке выполнения этапов Θ", current);
    if (lower(next.distances) == "auto") next.distances.clear();
    (void)Prepared(next);
    cfg = next;
}
void print_help() {
    std::cout << "Конструктор функций усиления секретности (C++17)\n"
              << "Без параметров открывается меню. С параметрами программа выполняет заданную композицию.\n"
              << "Параметры:\n"
              << "  --menu                       Открыть меню\n"
              << "  --preset custom|selected113  Своя композиция (по умолчанию) или вариант 113, T=2, SKIP_SMALL, Π между группами Θ\n"
              << "  --n 40960                    Размер кадра в битах (N = 40 × 2^k)\n"
              << "  --rate 0.125                 Коэффициент сжатия для строки шириной 40 бит\n"
              << "  --variant 113|123            Правило сдвига строк\n"
              << "  --T 2                        Число раундов\n"
              << "  --sequence lambda,theta:2,pi,theta:3\n"
              << "  --distance-exponents 0,4,1,3,...    Показатели расстояний для всех этапов Θ\n"
              << "  --seed 12345                 Начальное значение генератора\n"
              << "  --sac 500 --bic 400 --buc 400 --reps 10   Число испытаний и замеров (0 — пропустить)\n"
              << "  --export-nist output.bin --sequences 100    Записать файл для внешнего пакета NIST STS\n"
              << "  --help                       Показать справку\n";
}
void menu(Settings& cfg) {
    Settings saved_custom = cfg;
    for (;;) {
        std::cout << "\n========== КОНСТРУКТОР ФУНКЦИЙ УСИЛЕНИЯ СЕКРЕТНОСТИ ==========\n"
                  << "1. Настроить размер кадра, вариант, коэффициент сжатия, число раундов и генератор\n"
                  << "2. Задать порядок примитивов в раунде\n"
                  << "3. Выбрать проверки SAC, BIC, BUC и замер времени\n"
                  << "4. Задать расстояния между строками для этапов Θ\n"
                  << "5. Показать текущую конфигурацию\n"
                  << "6. Запустить выбранные проверки\n"
                  << "7. Записать выходной поток в файл для NIST STS\n"
                  << "8. Показать справку по командной строке\n"
                  << "9. Выбрать свою композицию или готовый вариант 113\n"
                  << "0. Выход\nВаш выбор: " << std::flush;
        std::string choice;
        if (!std::getline(std::cin, choice)) break;
        try {
            const int n = parse_int32(choice, "номер пункта меню");
            switch (n) {
                case 0: return;
                case 1: update_parameters(cfg); break;
                case 2: update_recipe(cfg); break;
                case 3: update_trials(cfg); break;
                case 4: update_distances(cfg); break;
                case 5: show_settings(cfg); break;
                case 6: run_diagnostics(cfg); break;
                case 7: {
                    const std::string path = ask("Имя выходного файла", "nist_output.bin");
                    const int count = parse_int32(ask("Число последовательностей", "10"), "число последовательностей");
                    export_nist(cfg, path, count);
                    break;
                }
                case 8: print_help(); break;
                case 9: {
                    Settings next = cfg;
                    const auto preset = lower(ask("1 — своя композиция, 2 — вариант 113 (SKIP_SMALL)", cfg.selected113 ? "2" : "1"));
                    if (preset != "1" && preset != "2" && preset != "custom" && preset != "selected113") throw std::invalid_argument("Неизвестная конфигурация");
                    next.selected113 = preset == "2" || preset == "selected113";
                    if (next.selected113 == cfg.selected113) break;
                    if (!next.selected113) { cfg = saved_custom; break; }
                    next.rounds = 2;
                    next.variant = 113;
                    (void)Prepared(next);
                    saved_custom = cfg;
                    cfg = next;
                    break;
                }
                default: std::cout << "Введите номер пункта от 0 до 9.\n";
            }
        } catch (const std::exception& e) {
            std::cerr << "Ошибка: " << e.what() << "\nНастройки сохранены без изменений.\n";
        }
    }
}
void parse_cli(Settings& cfg, int argc, char** argv) {
    bool explicit_recipe = false;
    for (int i = 1; i < argc; ++i) {
        const std::string key = argv[i];
        if (i + 1 >= argc) throw std::invalid_argument("Не задано значение параметра " + key);
        const std::string value = argv[++i];
        if (key == "--sequence" || key == "--distance-exponents") explicit_recipe = true;
        if (key == "--preset") {
            if (value != "custom" && value != "selected113") throw std::invalid_argument("Неизвестная конфигурация " + value);
            cfg.selected113 = value == "selected113";
        }
        else if (key == "--n") cfg.n = parse_int32(value, "N");
        else if (key == "--rate") cfg.rate = parse_double(value, "коэффициент сжатия");
        else if (key == "--variant") cfg.variant = parse_int32(value, "вариант");
        else if (key == "--T") cfg.rounds = parse_int32(value, "T");
        else if (key == "--sequence") cfg.sequence = value;
        else if (key == "--distance-exponents") cfg.distances = lower(value) == "auto" ? "" : value;
        else if (key == "--seed") cfg.seed = parse_uint64(value, "начальное значение генератора");
        else if (key == "--sac") cfg.metrics.sac_trials = parse_int32(value, "SAC");
        else if (key == "--bic") cfg.metrics.bic_trials = parse_int32(value, "BIC");
        else if (key == "--buc") cfg.metrics.buc_trials = parse_int32(value, "BUC");
        else if (key == "--reps") cfg.metrics.time_reps = parse_int32(value, "число замеров");
        else if (key == "--metric-seed") cfg.metrics.seed = parse_uint64(value, "начальное значение генератора для проверок");
        else if (key == "--export-nist") cfg.nist_path = value;
        else if (key == "--sequences") cfg.nist_sequences = parse_int32(value, "число последовательностей");
        else throw std::invalid_argument("Неизвестный параметр " + key);
    }
    if (cfg.selected113 && explicit_recipe)
        throw std::invalid_argument("В конфигурации selected113 порядок примитивов и расстояния заданы заранее");
}
} // namespace

static int run(int argc, char** argv) {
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
        std::cerr << "Ошибка: " << e.what() << "\n";
        return 1;
    }
}

#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
    return qkd::cli::run_windows(argc, argv, run);
}
#else
int main(int argc, char** argv) {
    return run(argc, argv);
}
#endif
