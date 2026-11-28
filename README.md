# Конструктор функций усиления секретности

Конструктор собирает раунд из примитивов Λ, Π и Θ и запускает выбранные проверки. Поместите [базовый модуль](https://github.com/Axoriant/qkd-privacy-amplification) и конструктор рядом в `C:\workspace`.

## Сборка и запуск меню

В Developer PowerShell для Visual Studio 2022:

```powershell
cd C:\workspace
cmake -S qkd-pa-constructor -B build-constructor -G "Visual Studio 17 2022" -A x64
cmake --build build-constructor --config Release
ctest --test-dir build-constructor -C Release --output-on-failure
$cli = '.\build-constructor\Release\qkd_pa_constructor.exe'
& $cli
```

В меню **1** задаёт размер кадра `N` и коэффициент сжатия `r`, **2** — порядок примитивов, **3** — проверки, **4** — расстояния. **5** показывает конфигурацию, **6** запускает проверки. Для готового варианта 113 выберите **9 → 2**.

## Запуск без меню

```powershell
# Готовый вариант 113: T=2, SKIP_SMALL
& $cli --preset selected113 --n 655360 --rate 0.125

# Своя композиция: Λ → Θ → Θ → Π → Θ в каждом из двух раундов
& $cli --n 40960 --rate 0.125 --T 2 --sequence 'lambda,theta:2,pi,theta' --sac 100 --bic 0 --buc 0 --reps 10
& $cli --help
```

В последнем примере выполняются 100 испытаний SAC-like и 10 замеров времени. Ноль отключает соответствующую проверку.
