# MATLAB interior-point (fmincon benzeri) çözücü — C/MEX

Amaç: MATLAB `fmincon` 'interior-point' algoritmasının C ile yazılmış, MEX olarak MATLAB'dan çağrılan bir eşdeğerini geliştirmek. Amaç ve kısıt fonksiyonlarında kullanılan Control System ve Robust Control Toolbox nesneleri ile fonksiyonları da C'ye taşınacak (SLICOT tabanlı). Böylece model hesapları da C'de, hızlı ve parfor/OpenMP güvenli biçimde yapılabilecek.

Hedef ortam: Windows 7+, MATLAB R2019b+, Visual Studio 2017 (MSVC), Parallel Computing Toolbox.

## Fazlar

| Faz | İçerik | Durum |
|---|---|---|
| Faz0 Nesne | Desteklenecek nesneler (`ss`, `tf`, `zpk`, `genss`, `tunableGain`, `AnalysisPoint`, `ultidyn`/`uss`) ve C çekirdeği | Tamam; N4'te MATLAB ile doğrulandı (2 tur) |
| Faz0b | Toolbox fonksiyonlarının C çekirdeği ve MEX'leri | Tamam: listedeki 70 fonksiyon (zaman gecikmeleri dahil) yazıldı ve N4'te MATLAB ile doğrulandı (son koşular 0 FAIL); sayısal fonksiyonlar (`eig`, `svd`, `interp1`, ...) Faz1'in çalışma kütüphanesine kaldı ([plan](docs/faz0b_plan.md)) |
| Faz1 | MATLAB → C dönüştürücü ve kabul testleri | Sürüyor: C çalışma kütüphanesi (mrt), dönüştürücü `ipc_c`, MEX derleyicisi `ipc_build` ve Control/Robust modelleri (C'de nesne olarak) yazıldı. `ipc_mex_test` ve `ipc_ctrl_test` koşularınızı bekliyor ([plan](docs/faz1_plan.md)) |
| Faz2 | Interior-point çözücü çekirdeği ve fmincon doğrulaması | — |
| Faz3 | Kalan seçenekler, performans, dokümantasyon | — |

Ayrıntılar: [docs/faz0_nesne_spesifikasyon.md](docs/faz0_nesne_spesifikasyon.md)

## Faz1 — temel fonksiyon referansı (sizin makinenizde)

[Listedeki](docs/faz1_temel_liste.md) MATLAB fonksiyonlarını ve dil kurallarını (indisleme, atama, birleştirme) sabit girdilerle çalıştırıp sonuçları kaydeder. Kodunuzdan hiçbir şey okunmaz.

```matlab
addpath matlab/ref
ip_ref_run('temel')      % yüklendi (10.12.2026)
ip_ref_run('rasgele')    % rng, rand, randn, randi, randperm, RandStream
ip_ref_run('temel2')     % 'temel'in kenar durumları (yaklaşık 1 dakika)
ip_ref_run('donustur')   % dönüştürücünün deneme fonksiyonları (birkaç saniye)
```

Yüklenecekler: `matlab/ref/out/ref_rasgele.mat`, `ref_temel2.mat`, `ref_donustur.mat` ve `ref_ozet.txt`.

## Faz1 — bütün Windows testleri tek komutla (sizin makinenizde)

Aşağıdaki iki denemeyi (`ipc_mex_test`, `ipc_ctrl_test`), hız/doğruluk ölçümünü (`ip_hiz_dogruluk`) ve yeni referans probunu (`ip_ref_run('temel4')`) sırayla çalıştırır. Bir bölüm hata verirse diğerleri yine çalışır; hata kimliği ve iletisi (dosya yolları silinmiş olarak) özete yazılır.

```matlab
addpath matlab/faz1 matlab/ref
ip_tum_testler
```

Yüklenecek tek dosya: `matlab/faz1/out/tum_raporlar.zip`. Bir bölümü atlamak için: `ip_tum_testler('Atla', {'hiz'})`.

## Faz1 — dönüştürücü denemesi (sizin makinenizde)

Deneme fonksiyonlarımızı (`tests/m/conv`) C'ye çevirir, Visual C++ 2017 ile MEX olarak derler ve MATLAB ile karşılaştırır. Derleyici seçili olmalı (`mex -setup C`). İlk çalıştırmada kütüphane derlendiği için birkaç dakika sürebilir.

```matlab
addpath matlab/faz1 matlab/ref
ipc_mex_test
```

Yüklenecek: `matlab/faz1/out/ipc_mex_rapor.txt`.

## Faz1 — Control/Robust örnek amaç ve kısıt fonksiyonları (sizin makinenizde)

Benim yazdığım örnek amaç/kısıt fonksiyonlarını (`tests/m/conv_ctrl/cc_*.m`: `tf`, `ss`, `zpk`, `feedback`, `stepinfo`, `margin`, `tunableGain`, `connect`, `getLoopTransfer`, `ultidyn`, `robstab`, `diskmargin`, `loopsens`, `lqr`, `c2d`, gecikmeler, …) C'ye çevirip MEX olarak derler ve MATLAB ile karşılaştırır. Model nesneleri MEX'e girdi olarak verilir ve çıktı olarak döner. İlk çalıştırmada Control katmanı C'ye çevrilip derlendiği için birkaç dakika sürebilir.

```matlab
addpath matlab/faz1
ipc_ctrl_test
```

Yüklenecek: `matlab/faz1/out/ipc_ctrl_rapor.txt`.

## Faz1 — kod envanteri (sonra, isteğe bağlı)

Amaç/kısıt kodunuzda kullanılan MATLAB dil yapılarını ve fonksiyonları listeler. Rapor yalnızca dil yapılarını, MATLAB/toolbox fonksiyon adlarını, seçenek sözcüklerini ve satır numaralarını içerir. Ayrıntılar [docs/faz1_plan.md](docs/faz1_plan.md)'de.

```matlab
addpath matlab/faz1 matlab/ctrl
R = ip_envanter({'amac_dosyaniz', 'kisit_dosyaniz'}, ...
    'Calistir', {@() amac_dosyaniz(x0), @() kisit_dosyaniz(x0)});   % 'Calistir' isteğe bağlı
```

Yüklenecekler: `matlab/faz1/out/envanter.txt` ve `envanter.mat`. Eşleşme dosyası (`ip_envanter_dosyalar.txt`) ilk girdi dosyanızın yanına yazılır; onu yüklemeyin.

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

3. **N4 — C kütüphanesinin MATLAB içinde doğrulanması.** `ctrl_mex`'i derler; N2'deki tüm durumları hem MATLAB'ın kendisiyle hem `ctrl_mex` ile çalıştırıp karşılaştırır; parfor işçilerinde bit düzeyinde aynılığı sınar; hız farkını ölçer. Sonunda `matlab/n4/out/n4_rapor.txt` yazılır.

   ```matlab
   addpath matlab/ctrl matlab/n4
   ctrl_build
   ip_n4_run('Parallel', true)
   ```

   Derlemeyi yenilemeden önce açık bir paralel havuz varsa kapatın (`delete(gcp('nocreate'))`): Windows, işçilerin yüklediği MEX dosyasını kilitler.

`n0_rapor.txt`, `matlab/ref/out/` klasörünü ve `n4_rapor.txt` dosyasını geri gönderin (ör. `dev` dalına ekleyerek).

4. **N4 sonrası ek tur.** Ek referans kategorisi (`extra`) ve düzeltmelerden sonra N4'ün tekrarı:

   ```matlab
   delete(gcp('nocreate'))
   addpath matlab/ref matlab/ctrl matlab/n4
   ip_ref_run('extra')
   ctrl_build
   ip_n4_run('Parallel', true)
   ```

   Geri gönderilecekler: `matlab/ref/out/ref_extra.mat`, `matlab/ref/out/ref_ozet.txt`, `matlab/n4/out/n4_rapor.txt`, `matlab/n4/out/n4_sonuc.mat`.

5. **Faz0b referans turu.** Listedeki toolbox fonksiyonları için MATLAB'ın davranışını ölçer (`query`, `freq`, `time`, `disc`, `loop`; yalnızca rastgele sistemler) ve yazılmış ilk grubu N4 ile doğrular:

   ```matlab
   delete(gcp('nocreate'))
   addpath matlab/ref matlab/ctrl matlab/n4
   ip_ref_run('query', 'freq', 'time', 'disc', 'loop', 'Parallel', true)
   ctrl_build
   ip_n4_run('Parallel', true)
   ```

   Geri gönderilecekler: `matlab/ref/out/` altındaki `ref_query.mat`, `ref_freq.mat`, `ref_time.mat`, `ref_disc.mat`, `ref_loop.mat` ve `ref_ozet.txt`; `matlab/n4/out/n4_rapor.txt` ve `n4_sonuc.mat`.

6. **Round 6: kural sondaları ve round-5 düzeltmelerinin doğrulanması.** Yeni `probe` kategorisi MATLAB'ın açık kalan birkaç kuralını ölçer (tekil E'li tanımlayıcı modellerin açık biçimi, uygun olmayan `tf`'nin `ss` gerçeklemesi, `minreal` toleransının derece ile değişimi, tek çıktılı `pade(T, N)`); `query` kategorisindeki betik hatası giderildiği için o kategori yeniden üretilir:

   ```matlab
   delete(gcp('nocreate'))
   addpath matlab/ref matlab/ctrl matlab/n4
   ip_ref_run('probe')
   ip_ref_run('query', 'Resume', false)
   ctrl_build
   ip_n4_run('Parallel', true)
   ```

   Geri gönderilecekler: `matlab/ref/out/ref_probe.mat`, `ref_query.mat`, `ref_ozet.txt`; `matlab/n4/out/n4_rapor.txt` ve `n4_sonuc.mat`.

### Kütüphaneyi MATLAB'dan kullanmak (deneme)

```matlab
G = tf(1, [1 3 2]);
T = ctrl_call('feedback', G, 2)            % MATLAB'daki feedback(G, 2) ile aynı
S = ctrl_eval('ss', G)                     % sonuç düz struct olarak (A, B, C, D, E, Ts)
```

`ctrl_call` / `ctrl_eval` MATLAB işlem adlarını alır (`ss`, `tf`, `zpk`, `plus`, `mtimes`, `feedback`, `connect`, `minreal`, `getValue`, `setBlockValue`, ...). Desteklenmeyen bir kullanımda `ctrl:unsupported` hatası verir.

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

```bash
python3 tests/py/test_analysis.py
```

```bash
python3 tests/py/test_robust.py
```

```bash
python3 tests/py/test_delay.py
```

```bash
python3 tests/py/ref_delay_check.py
```

Gerekenler: gcc, cmake, ILP64 OpenBLAS (`libopenblas64`), Python 3 + numpy + scipy.

## Klasörler

| Klasör | İçerik |
|---|---|
| `ctrl/` | C çekirdeği (`include/ctrl/*.h`, `src/*.c`) |
| `mex/` | MEX kaynakları (`n0/` araç zinciri testi, `ctrl/` nesne katmanı ağ geçidi) |
| `matlab/n0/` | N0 derleme ve çalıştırma betikleri |
| `matlab/ref/` | N2 referans üretim betikleri |
| `matlab/ctrl/` | `ctrl_mex` derleme, paketleme ve çağırma (`ctrl_build`, `ctrl_call`, `ctrl_eval`, ...) |
| `matlab/n4/` | N4 doğrulama, parfor ve zamanlama betikleri |
| `tests/c/` | C birim testleri |
| `tests/py/` | Referans karşılaştırma aracı |
| `docs/` | Spesifikasyonlar |
