# QKD PA constructor — experimental CLI

A **second, separate repository** that extends [qkd-privacy-amplification](https://github.com/Axoriant/qkd-privacy-amplification) via its reusable `qkd_core` CMake library. This is a working command-line MVP, not a graphical drag-and-drop editor.

Configure the list and order of Λ₁, Π₁/Π₂ and individual Θ₃ stages, repeat the recipe T times, then automatically call base-module diagnostic SAC/BIC/BUC and timing.

One Γ₁ compression is applied at the end. Global Θ stage numbering continues across all rounds. For nonconsecutive distance schedules, pass `--distance-exponents` as a comma-separated integer sequence in **stage order**. The count must match the total number of Θ calls.

## Build

Clone/extract both repositories side-by-side:

```
workspace/
  qkd-privacy-amplification/
  qkd-pa-constructor/
```

Windows / Visual Studio 2022:

```powershell
cmake -S qkd-pa-constructor -B qkd-pa-constructor/build -A x64
cmake --build qkd-pa-constructor/build --config Release
```

Example:

```powershell
.\qkd-pa-constructor\build\Release\qkd_pa_constructor.exe --n 40960 --rate 0.125 --variant 113 --T 3 --sequence lambda,theta,theta,pi,theta --sac 500 --bic 400 --buc 400
```

Distance schedule example (for 1280 input bits, R=32, L=5): `--T 1 --sequence lambda,pi,theta,theta,theta --distance-exponents 0,4,2`.

This first constructor supports Λ₁/Π₁/Π₂/Θ₃/Γ₁. Other operators and a graphical interface are **future extensions**, not finished capabilities. Toeplitz lives in the base module as a standalone hash method, not a composable CA primitive. Tests are diagnostic; they are not NIST STS or a security proof.