# MATLAB interior-point (fmincon benzeri) çözücü — C/MEX

Amaç: MATLAB `fmincon` 'interior-point' algoritmasının C ile yazılmış, MEX olarak MATLAB'dan çağrılan bir eşdeğerini geliştirmek. Amaç ve kısıt fonksiyonlarında kullanılan Control System ve Robust Control Toolbox nesneleri ile fonksiyonları da C'ye taşınacak (SLICOT tabanlı). Böylece model hesapları da C'de, hızlı ve parfor/OpenMP güvenli biçimde yapılabilecek.

Hedef ortam: Windows 7+, MATLAB R2019b+, Visual Studio 2017 (MSVC), Parallel Computing Toolbox.

## Fazlar

| Faz | İçerik | Durum |
|---|---|---|
| Faz0 Nesne | Desteklenecek nesneler (`ss`, `tf`, `zpk`, `genss`, `tunableGain`, `AnalysisPoint`, `ultidyn`/`uss`) ve C çekirdeği | Sürüyor |
| Faz0b | Toolbox fonksiyonlarının C çekirdeği ve MEX'leri (liste bekleniyor) | — |
| Faz1 | MATLAB → C dönüştürücü ve kabul testleri | — |
| Faz2 | Interior-point çözücü çekirdeği ve fmincon doğrulaması | — |
| Faz3 | Kalan seçenekler, performans, dokümantasyon | — |

Ayrıntılar: [docs/faz0_nesne_spesifikasyon.md](docs/faz0_nesne_spesifikasyon.md)

## Sizin makinenizde çalıştırılacaklar (Faz0 Nesne)

MATLAB'ı açın ve depo kök klasörüne geçin.

1. **N0 — araç zinciri testi.** VS2017 ile MEX derlemeyi, MATLAB LAPACK/BLAS bağlantısını, OpenMP'yi ve parfor'u dener. Sonunda `matlab/n0/n0_rapor.txt` yazılır.

   ```matlab
   addpath matlab/n0
   ip_n0_run
   ```

2. **N2 — MATLAB referans verisi.** Rastgele sistemlerle MATLAB'ın nesne davranışını ölçer. Sizin modellerinizi ve kodunuzu kullanmaz. Çıktılar `matlab/ref/out/` klasörüne yazılır.

   ```matlab
   addpath matlab/ref
   ip_ref_run('Parallel', true)
   ```

   Kategoriler paralel işçilerde çalışır. Yarıda kesilirse (Ctrl+C) aynı komut kaldığı yerden devam eder; biten kategoriler atlanır. Takılan bir durumu bulmak için `ip_ref_run('Verbose', true)` kullanın.

`n0_rapor.txt` dosyasını ve `matlab/ref/out/` klasörünü geri gönderin (ör. `dev` dalına ekleyerek).

## Linux geliştirme ve test (bu depoda)

```bash
cmake -S . -B build && cmake --build build && ctest --test-dir build --output-on-failure
```

```bash
cmake -S . -B build-asan -DCTRL_SANITIZE=address && cmake --build build-asan && ./build-asan/test_ss
```

```bash
python3 tests/py/ref_check.py matlab/ref/out/ref_*.mat
```

Gerekenler: gcc, cmake, ILP64 OpenBLAS (`libopenblas64`), Python 3 + numpy + scipy.

## Klasörler

| Klasör | İçerik |
|---|---|
| `ctrl/` | C çekirdeği (`include/ctrl/*.h`, `src/*.c`) |
| `mex/` | MEX kaynakları (`n0/` araç zinciri testi) |
| `matlab/n0/` | N0 derleme ve çalıştırma betikleri |
| `matlab/ref/` | N2 referans üretim betikleri |
| `tests/c/` | C birim testleri |
| `tests/py/` | Referans karşılaştırma aracı |
| `docs/` | Spesifikasyonlar |
