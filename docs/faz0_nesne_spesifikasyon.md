# Faz0 Nesne — Spesifikasyon (N1)

Sürüm 2 · 2026-11-30 · N2 (R2019b) bulguları işlendi.

Bu doküman, interior-point projesinin C kütüphanesinde (ctrl) hangi Control System ve Robust Control Toolbox nesnelerinin, hangi kurallarla destekleneceğini tanımlar. Analiz fonksiyonları (`hinfnorm`, `freqresp` vb.) bu adımın konusu değildir; onlar fonksiyon listesiyle Faz0b'de ele alınacak.

## 1. Kapsam

### 1.1 Nesneler

| Nesne | Durum | Not |
|---|---|---|
| `ss` | Destekleniyor | Sürekli ve ayrık zaman |
| `dss` (tanımlayıcı, E matrisli `ss`) | Destekleniyor | Tekil E dahil; uygun olmayan (improper) modeller bu biçimde tutulur |
| `tf` | Destekleniyor | `tf('s')`, `tf('z',Ts)` dahil; uygun olmayan (improper) `tf` de |
| `zpk` | Destekleniyor | `zpk('s')` dahil; uygun olmayan `zpk` de |
| `genss` | Destekleniyor | `connect` sonucu olarak veya `genss(ss(...))` ile; uygun olmayan parçalar içerebilir |
| `genmat` | Destekleniyor | `genss`'in `A`, `B`, `C`, `D` alanları |
| `tunableGain` | Destekleniyor | Skaler, çok kanallı ve birden fazla blok |
| `AnalysisPoint` | Destekleniyor | Blok olarak veya `connect`'in APs argümanıyla |
| `ultidyn` | Destekleniyor | Yalnız 1×1, varsayılan değerler (GainBounded, Bound=1); birden fazla blok olabilir |
| `uss` | Destekleniyor | `ultidyn` içeren modeller |
| `realp` | Altyapı hazır | Şu an kullanılmıyor; LFT yapısı destekliyor |
| `pid`, `frd`, gecikmeler, model dizileri | Kapsam dışı | — |

### 1.2 Özellikler

| Özellik | Kural |
|---|---|
| `Ts` | `0` sürekli, `>0` ayrık, `-1` belirtilmemiş ayrık |
| `InputName`, `OutputName` | Vektör açılımı dahil (`'u'` → `u(1)`, `u(2)`). Adlar C'ye girmez; dönüştürücü dönüşüm sırasında indekslere çözer. |
| `Name`, `StateName`, `Notes`, `UserData` | Yok sayılır |

### 1.3 İşlemler

| Grup | İşlemler |
|---|---|
| Oluşturma | `ss`, `tf`, `zpk`, `genss`, `tunableGain`, `AnalysisPoint`, `ultidyn`, `sumblk` |
| Veri | `sys.A`, `sys.B`, `sys.C`, `sys.D`; `ssdata`, `tfdata`, `zpkdata` |
| Değer | `getValue`, `getBlockValue`, `setBlockValue`, `T.Blocks.K.Gain.Value = …`, `NominalValue` |
| Aritmetik | `+`, `-`, `*`, `/`, `\`, `inv`, `^`, tek terimli `-` |
| Birleştirme | `[ , ]`, `[ ; ]`, `append`, `blkdiag`, `sys(i,j)` |
| Boyut | `size`, `length`, `numel`, `ndims`, `order`, `isempty` |
| Bağlama | `series`, `parallel`, `feedback`, `lft`, `connect` (APs argümanı dahil) |
| Sadeleştirme | `minreal` (`ss`, `tf`, `zpk`), `sminreal` |

## 2. Kurallar

**K-1. Sınıf önceliği.** MATLAB'daki gibidir: `double` < `tf` < `zpk` < `ss` < `uss` < `genss`.
- Bir `tunableGain` ya da `AnalysisPoint` içeren her sonuç `genss` olur.
- Sayısal bir model `ultidyn` ile birleşirse sonuç `uss` olur.
- `uss` ile `tunableGain` birleşirse sonuç `genss` olur.

**K-2. LFT temsili.** `genss`, `uss` ve `genmat` şu üç parçayla tutulur:
- sabit bir `ss` (ya da matris) M,
- blok listesi,
- M'nin son giriş/çıkış kanallarının bu bloklara kapatıldığı alt LFT: `Fl(M, blkdiag(bloklar))`.

`getValue`, bu LFT'yi blokların o anki değerleriyle kapatır. Kapsamdaki bloklar değerlendirme anında statiktir: `tunableGain` bir kazanç matrisi, `AnalysisPoint` kapalıyken birim matris, `ultidyn` nominal değerde 0'dır. Bu yüzden sonucun durumları M'nin durumlarıdır.

**K-3. Yapı bir kez, değerler her çağrıda.** Dönüştürücü `connect` yapısını (blok adları, boyutlar, bağlantılar, `Ts`) dönüşüm sırasında bir kez çözer. Her çağrıda yalnızca sayısal değerler güncellenir. x üç yoldan girebilir:
- (a) bloğu x ile kurup `connect`'i çağırmak,
- (b) önceden kurulmuş bir `genss`'i `setBlockValue` ile ya da `Blocks.*.Value` ataması ile güncellemek,
- (c) x'i `ss`/`tf` matrislerine ya da katsayılarına koyup sonra `connect`'i çağırmak.

Üç yol da desteklenir. Şart: topoloji x'e bağlı olmamalı. Dönüştürücü bunu denetler ve ihlali satır numarasıyla bildirir.

**K-4. Realizasyon.**

| Kaynak | Birebir aynı olması gereken |
|---|---|
| `ss(A,B,C,D)`, `genss(A,B,C,D)` | Matris elemanları (girilen matrislerin kendisi) |
| `connect` sonucu `genss`'in `A`, `B`, `C`, `D` değeri | Hedef: eleman bazında aynı. Durum sırası blok sırasıdır. `tf`/`zpk` bloklarının `ss` gerçeklemesi N2 ile ölçülecek. |
| Diğer bileşik ve dönüştürülmüş nesneler | Sınıf, boyut, durum sayısı, adlar, giriş-çıkış davranışı. Matris elemanları serbesttir. |

Bileşik işlemlerde durum sırası MATLAB'daki gibidir: ilk işlenenin durumları önce gelir. `a*b` için `[xa; xb]`; `series(a,b)` = `b*a` için `[xb; xa]`.

**K-5. Kök sırası.** `pole`, `zero` ve `zpkdata` sonuçlarında MATLAB'ın kendi LAPACK'i (libmwlapack) aynı yoldan kullanılır. Sıra N2 ile ayrıca doğrulanacak.

**K-6. MEX kapısı.** Kütüphane MEX fonksiyonları doğal MATLAB nesnelerini alır. İnce bir `.m` sarmalayıcı veriyi `ssdata`, `tfdata`, `zpkdata`, `getLFTModel` ve `lftdata` ile çıkarıp C çekirdeğine verir.

**K-7. `minreal`.**
- Sadeleştirme yalnızca `minreal` içinde yapılır. Dönüşümler (`ss(tf)` vb.) MATLAB gibi sadeleştirme yapmaz, yani `minreal` çağrılmadıkça durum sayısı değişmez.
- `ss` için SLICOT TB01PD kullanılır. `tf` ve `zpk` için MATLAB'ın eşleştirme ve tolerans kuralları uygulanır.
- Durum sayısı çalışma sırasında değişebilir. Her nesnenin dönüşümde belirlenen bir üst sınırı (kapasitesi) vardır; iş alanı bu sınıra göre önceden ayrılır.
- **Sayısal türev riski:** `minreal` süreksizdir. Sorun Faz1'in türev tutarlılık testiyle yakalanır. Faz2'de isteğe bağlı bir "sadeleştirme kararını dondurma" seçeneği düşünülecek.

**K-8. Örnekleme zamanı.**
- Eşit `Ts` değerleri birleşir.
- `Ts=0` olan statik bir kazanç her `Ts` ile birleşir.
- `-1`, pozitif bir `Ts` ile birleşince o `Ts`'yi alır.
- Sürekli ile ayrık birleşmez; farklı pozitif `Ts` değerleri de birleşmez. Bu durumlarda hata verilir.

**K-10. Tanımlayıcı modeller.** `dss` ve uygun olmayan `tf`/`zpk`/`genss` desteklenir.
- C'de `ctrl_ss` bir E matrisi taşır; E yoksa birim matris kabul edilir (MATLAB'daki `E = []`).
- Tüm işlemler E ile çalışır: birleştirmelerde E blok köşegen olur, statik bağlantılar E'yi değiştirmez, frekans yanıtı `(sE - A)^-1` ile hesaplanır.
- Uygun olmayan bir `tf`/`zpk`, `ss`'e çevrilince tekil E'li bir model olur. Örneğin `(s^2+2s+3)/(s+2)` için MATLAB'da durum sayısı 3'tür.
- Tanımlayıcı modellerde `minreal` için SLICOT TG01JD (ve ilgili TG01 rutinleri) kullanılacak.

**K-9. `ultidyn` kimliği adıdır.** Aynı adı taşıyan bloklar tek belirsizliktir: `blkdiag(d,d)` = diag(Δ,Δ). Bağımsız bloklar farklı adlar gerektirir. Dönüştürücü tekrarlanan adları "tekrarlı blok" olarak raporlar.

## 3. C katmanı (ctrl)

### 3.1 Genel ilkeler

- **Dil:** MSVC 2017 ile derlenebilen C89/C99 alt kümesi. VLA, `_Complex` ve atanmış ilklendirici (designated initializer) kullanılmaz. Karmaşık sayılar için `ctrl_cplx` tipi kullanılır; bu tip `mxComplexDouble` ile bellekte aynı düzendedir.
- **Durumsuzluk:** Global veya statik değişken durum yoktur. Her fonksiyon yeniden girişli (reentrant) olduğu için OpenMP iş parçacıklarında ve parfor işçilerinde güvenle çalışır.
- **Bellek:** Kütüphane `malloc` kullanmaz. Tüm bellek çağıranın verdiği arena'dan (`ctrl_arena`) gelir. Sonuçlar arena sıfırlanana kadar geçerlidir; `peak` alanı iş alanını boyutlandırmak için kullanılır.
- **Matrisler:** Sütun öncelikli, satır sayısı kadar öndeki boyutla tutulur (MATLAB düzeni).
- **Hata kodları:** Tüm fonksiyonlar `ctrl_status` döndürür: `CTRL_OK` ya da `CTRL_E_DIM`, `CTRL_E_TS`, `CTRL_E_SINGULAR`, `CTRL_E_NOMEM` gibi negatif değerler.
- **LAPACK/BLAS:** 64 bit tam sayılar (`ptrdiff_t`) kullanılır.
  - MATLAB'da `-lmwlapack -lmwblas` ile bağlanır; Windows'ta sembol adları alt çizgisizdir.
  - Linux geliştirme ortamında ILP64 OpenBLAS kullanılır. Gizli Fortran dize uzunlukları `CTRL_F77_STRLEN` ile verilir.
- **İş parçacıkları:** Paralel bölge içinde hiçbir `mx*` fonksiyonu çağrılmaz, çünkü `mxMalloc` iş parçacığı güvenli değildir.

### 3.2 API (`ctrl/include/ctrl/`)

| Başlık | İçerik |
|---|---|
| `ctrl.h` | Tipler (`ctrl_int`, `ctrl_cplx`), durum kodları, arena, `Ts` birleştirme kuralı |
| `ctrl_ss.h` | `ss`/`dss`: oluşturma, aritmetik (`plus`, `mtimes`, `inv`, `mpower`, ...), birleştirme (`append`, `horzcat`, `vertcat`, `subsys`), bağlama (`icon`, `feedback`, `series`, `parallel`, `lft`), `sminreal`, `evalfr`, `freqresp` |
| `ctrl_tf.h` | `tf` saklama (MATLAB düzeni), `tf` → `ss` (birebir MATLAB gerçeklemesi, uygun olmayan `tf` için tanımlayıcı) |
| `ctrl_zpk.h` | `zpk` saklama (eşlenik çift denetimi), `zpk` → `tf`, `zpk` → `ss` |
| `ctrl_conv.h` | `roots`, `tf` → `zpk`, `ss` → `zpk`, `ss` → `tf` |
| `ctrl_sys.h` | Sınıf yönlendirmesi (`tf < zpk < ss`): dönüşüm, aritmetik, birleştirme, `feedback`, `series`, `parallel`, `order`, `isproper` |
| `ctrl_lft.h` | `genss`/`uss`: bloklar (`tunableGain`, `AnalysisPoint`, `ultidyn`, `realp`), `getValue`, `setBlockValue`, aritmetik, birleştirme, `feedback`, `subsys`, `connect` (indeks planı) |
| `ctrl_minreal.h` | `minreal` (`ss`: merdiven biçimi; `tf`/`zpk`: kutup-sıfır sadeleştirmesi) |

`ctrl_ss_icon` genel statik bağlantıdır: `uP = M yP + N v`, `z = Q yP + R v`. `feedback`, `lft`, `parallel` ve `connect` bunun üzerine kurulur.

### 3.3 MEX ağ geçidi ve MATLAB tarafı (N4)

- `mex/ctrl/ctrl_mex.c`: tek giriş noktası, `R = ctrl_mex(op, args...)`. Modeller düz `struct` olarak gelir ve döner:
  - `ss`: `cls, A, B, C, D, E ([] = açık), Ts`
  - `tf`: `cls, num, den` (satır vektörlerinden hücreler), `Ts`
  - `zpk`: `cls, z, p` (sütun vektörlerinden hücreler), `k`, `Ts`
  - `genss`/`uss`: `cls, M` (`ss` yapısı), `blk` (`type, id, ny, nu, value, offset`), `occ` (her geçişin blok indisi, 1 tabanlı), `kind`; sonuçlarda ayrıca `value` (= `getValue`)
  - Arena her çağrıda `mxMalloc` ile ayrılır; yetmezse büyütülüp yeniden denenir. Global durum yoktur.
- `matlab/ctrl/`:
  - `ctrl_build`: MSVC 2017 ile derleme (`-R2018a`, `-lmwlapack -lmwblas`)
  - `ctrl_pack` / `ctrl_unpack`: MATLAB nesnesi ↔ `struct`. `genss`/`uss` için `getLFTModel` kullanılır; ayarlanabilir blokların değeri H'ye katlanmış olduğundan `offset = value` verilir, `AnalysisPoint` ve `ultidyn` için 0.
  - `ctrl_connect_plan`: `connect` sinyal adlarını indeks planına çevirir (vektör adları `u` → `u(1)`, `u(2)`, ...; `APs` argümanı ayrı `AnalysisPoint` blokları olarak). Dönüştürücü bu işi bir kez, dönüştürme anında yapacak.
  - `ctrl_eval` / `ctrl_call`: MATLAB işlem adlarıyla C kütüphanesini çağırır (`ctrl_call('feedback', G, K)`); `ctrl_eval` sonucu `struct`, `ctrl_call` MATLAB nesnesi olarak verir.

## 4. Doğrulama

| Araç | Ne yapar | Nerede |
|---|---|---|
| N0 `matlab/n0/ip_n0_run.m` | VS2017 + R2019b ile MEX derleme, LAPACK/BLAS, OpenMP ve parfor testi; rapor yazar | Sizin makineniz |
| N2 `matlab/ref/ip_ref_run.m` | Rastgele sistemlerle (sizin modelleriniz değil) MATLAB davranışını `.mat` dosyalarına kaydeder | Sizin makineniz |
| `tests/c/test_ss.c` | Her işlemi frekans yanıtıyla doğrular; durum sırası, hata yolları, arena; 8 iş parçacıklı bit düzeyinde aynılık | Linux (gcc, ASan/UBSan, TSan) |
| `tests/c/test_tf.c`, `test_zpk.c` | `tf`/`zpk` saklama, gerçekleme, dönüşüm ve işlemler | Linux |
| `tests/py/ref_check.py` | N2 durumlarını C kütüphanesine yeniden oynatır; yapı, giriş-çıkış ve realizasyonu karşılaştırır | Linux |
| N4 `matlab/n4/ip_n4_run.m` | N2 durumlarını MATLAB'da hem MATLAB hem `ctrl_mex` ile çalıştırıp karşılaştırır; parfor'da bit düzeyinde aynılık; hız ölçümü | Sizin makineniz |

Kabul ölçütleri:

| Ölçülen | Eşik |
|---|---|
| Sınıf, boyut, durum sayısı, durum sırası, adlar | Birebir aynı |
| Doğrudan kurulan ve bağlanan `ss` matrisleri | ≤ 1e-12 bağıl |
| Giriş-çıkış davranışı (frekans yanıtı) | ≤ 1e-9 bağıl (hedef 1e-12) |
| Hata davranışı | MATLAB hata veriyorsa C de hata döndürür |
| Çok iş parçacıklı çalışma | Bit düzeyinde aynı sonuç |

## 5. N2 bulguları (R2019b Update 9, Control 10.7, Robust 6.7)

Sizin makinenizde üretilen 995 referans durumundan elde edilen sonuçlar. C'nin şu an kapsadığı 149 `ss` durumunun tamamı yapı, giriş-çıkış ve matris elemanı bakımından MATLAB ile birebir aynı.

| # | Konu | Sonuç |
|---|---|---|
| 1 | `a*b` durum sırası | **Doğrulandı:** `[xa; xb]`, A = `[Aa, Ba*Cb; 0, Ab]` |
| 2 | `uminus`, `k*sys`, `sys*k` | **Doğrulandı:** `uminus` ve `k*sys` C ile D'yi, `sys*k` B ile D'yi ölçekler |
| 3 | `sys^k` | Pozitif k için soldan birikimli. Negatif k için **`inv(sys^k)`** (C kodu buna göre düzeltildi). |
| 4 | `sys(i,j)` | **Doğrulandı:** tüm durumlar korunur |
| 5 | SISO ile MIMO | `+`/`-`: SISO durumları paylaşılarak `ones(p,m)` ile genişler. `*`: SISO'nun k kopyası köşegene dizilir. İkisi de uygulandı ve doğrulandı. MIMO*SISO için veri yok; simetrik kural varsayıldı. |
| 6 | Statik kazanç ile ayrık sistem | **Doğrulandı:** `Ts=0` olan statik kazanç her `Ts` ile birleşir |
| 7 | D'si tekil `ss`'in `inv`'i | MATLAB tanımlayıcı model döndürüyor: A = `[A B; C D]`, E = `blkdiag(E, 0)`, B = `[0; -I]`, C = `[0 I]`. **Uygulandı** (tekillik ölçütü rcond(D) < eps). |
| 8 | `tf` saklama | Pay ve payda öndeki sıfırlarla eşit uzunluğa getirilir; paydanın öndeki sıfırları atılır; katsayılar normalize edilmez. Uygun olmayan (improper) `tf` kabul edilir. |
| 9 | `ss(tf)` gerçeklemesi (SISO) | **Çözüldü (40/40 birebir):** payda mönik yapılır; kontrol edilebilir eşlik biçimi A0, B0 = e1, C0 = b − d·a kurulur. Ölçek: D_A = LAPACK `dgebal('S')`(A0); c = round(½·log2(‖D_A⁻¹B0‖₁ / ‖C0·D_A‖₁)); T = 2^c·D_A; A = T⁻¹A0T, B = T⁻¹B0, C = C0T. |
| 10 | MIMO `tf` → `ss` | **Çözüldü (82/82 birebir, C'de uygulandı):** sütun bazlı gerçeklemede her sütunda mönik paydası birebir aynı olan girdiler tek bir kontrol edilebilir eşlik bloğunu paylaşır; payı sıfır olan girdi durum üretmez; her girdinin payı kendi paydasının baş katsayısıyla bölünür. Her satırın tek ortak paydası varsa ve durum sayısı daha küçükse satır bazlı (gözlenebilir eşlik) gerçekleme seçilir. Ölçek kayması `round(½·log2(norm(B,1)/norm(C,1)))` (satır bazlıda `norm(B.',1)/norm(C.',1)`), MATLAB `norm` anlamıyla (tek satır/sütunda vektör normu). EKOK kullanılmaz. |
| 11 | `genss` A/B/C/D | `T.A` **sayısal (double)** döner ve `getValue(T).A`'ya eşittir. `getLFTModel` H'yi blokların o anki değerlerinde verir (bloklar sapma olarak normalize). |
| 12 | `genss(A,B,C,D)` | R2019b'de **geçersiz**. Kullanıcı `genss(ss(A,B,C,D))` ya da `ss`/`tf`/`zpk` + `connect` kullanıyor; `genss(ss(...)).A` girilen A'nın aynısı. |
| 13 | `length`, `numel`, `ndims` | LTI için `length` = max(ny, nu) (boşsa 0), `numel` = 1, `ndims` = 2 |
| 14 | `order` | `tf`/`zpk` için gerçekleme durum sayısı (2×2, derece 2 → 8). `genmat` (double) için tanımsız. |
| 15 | `ss(D, Ts)` | R2019b'de geçersiz yazım |
| 16 | `ultidyn` adları | `blkdiag(d,d)` ve aynı adlı yeni nesne tek blok ('delta') verir; farklı adlar iki blok verir. **Doğrulandı.** |
| 17 | `connect` Simplify, `minreal` toleransı | Bkz. 25 ve 26 |
| 18 | Tanımlayıcı modelin `inv`'i | D tersinir olsa bile MATLAB genişletilmiş tanımlayıcı biçimi döndürür (durum sayısı nx+ny). Uygulandı. |
| 19 | Uygun olmayan modelde `minreal`, `ssdata` | MATLAB hata verir ("cannot be used for improper models", "use dssdata"). C de aynı durumda hata döndürecek. |
| 20 | `zpk` → `ss` | **SISO çözüldü (78/78 birebir, C'de uygulandı):** kutup ve sıfır varlıkları (gerçek ya da eşlenik çift) büyüklüğe göre sıralanır; her sıfır, alabilecek ilk kutba eklenir (gerçek kutup 1 gerçek sıfır, karmaşık çift 2 sıfıra kadar; gerçek kutba düşen karmaşık sıfır çifti sıradaki boş gerçek kutupla ikinci dereceden bölüm kurar). Bölümler sıfır alma sırasıyla, sonra sıfırsız kutuplar; çıkıştan girişe kaskat. Bloklar: `[σ ω; −ω σ]` (ω ≥ 1), `[σ 1; −ω² σ]` (ω < 1), `[p1 1; 0 p2]`; bölüm B'si `sqrt(norm(c0))`; kazanç C'ye, sonra 2'nin kuvvetiyle B/C dengesi; k = 0 → statik sıfır. **MIMO:** farklı kutuplu girdiler birebir; aynı kutup kümesini paylaşan girdiler durumları paylaşır (durum sayısı ve giriş-çıkış birebir), ancak MATLAB'ın bu gruplardaki durum ölçeklemesi henüz çözülmedi (açık madde). |
| 21 | Uygun olmayan `tf`/`zpk` → `ss` | Tanımlayıcı model. Durum sayısı = uygun kısmın derecesi + her sütun için (en yüksek polinom derecesi + 1); polinom kısmı nilpotent zincirlerle gerçeklenir. Sınıf, boyut, derece ve giriş-çıkış birebir. |
| 22 | Dönüşümler | `roots` eşlik matrisinin özdeğerleriyle (`dgeev`). `tf` → `zpk` sıfır kökleri öne koyar. `ss` → `zpk`: kanal başına `sminreal`, kutuplar `eig(A)` ya da sonlu `eig(A,E)`, sıfırlar `dggev` ile, kazanç Markov parametresinden ya da değerlendirmeyle. Değerler birebir; bazı girdilerde kök sırası farklı (açık madde, değerler etkilenmez). |
| 23 | `tf`/`zpk` aritmetiği | `tf +`: n1·d2 ± n2·d1 / d1·d2, sadeleştirme yok. `zpk *`: sıfır ve kutuplar birleştirilir. `zpk +`: toplam payın kökleri. SISO `feedback` kapalı formülle; MIMO `feedback`/`inv` `ss` üzerinden. Öncelik `tf < zpk < ss < uss < genss`. 171 `tf` ve 212 `zpk` durumunda katsayılar/değerler birebir. |
| 24 | `genss`/`uss` (LFT) | M'nin girişleri `[u; w]`, çıkışları `[y; z]`; bloklar kimlikle (MATLAB'da ad) tanınır, her geçiş ayrı kanaldır. `getLFTModel` ayarlanabilir blokları o anki değerinde H'ye katlar (Δ = K − K0); `AnalysisPoint` ve `ultidyn` katlanmaz. `genss(ss)` blok içermese de `genss` kalır (sınıf tabanı). |
| 25 | `connect` | Bloklar verilen sırayla eklenir (durum sırası), statik bağlantı (`ctrl_ss_icon`) kurulur, sonra `sminreal`. Sayısal `connect` 20/20 birebir; `genss` sonuçlarında `T.A` (= `getValue(T).A`) birebir. Harici giriş, aynı adlı blok çıkışına göre önceliklidir. |
| 26 | `minreal` | `tf`/`zpk`: varsayılan tol = sqrt(eps); \|z − p\| ≤ tol·max(1, \|p\|) olan çiftler sadeleşir. `ss`: merdiven (staircase) biçimi, eşik tol·norm([A B],1). 39 `ss` durumunun 36'sı birebir; 3 sınır durumda (neredeyse kontrol edilemeyen modlar, 1e-7 ve 1e-3) durum sayısı 1 fazla (açık madde). Uygun olmayan `ss`'de MATLAB hata verir, `tf`/`zpk`'da vermez. |
| 27 | Sorgular | `size`, `length`, `numel`, `ndims`, `isempty`, `order`, `isproper` MATLAB ile aynı. |
| 28 | Özet (Linux, 1266 durum) | Yapı+G/Ç 503, `tf` 171, `zpk` 212, LFT 105, sayısal 156 geçti; 18 durumda ikisi de hata verdi; 3 başarısız (madde 26). `ss` sonuçlarında 436 realizasyon birebir, 67 farklı ama yapı ve G/Ç aynı: çoğu tanımlayıcı (uygun olmayan) modeller (E okunmadığı için yeterli), `ss` `minreal` sonuçları (aynı derece, farklı durum dönüşümü) ve paylaşımlı MIMO `zpk` grupları. |
| 29 | N4 (sizin makineniz, MSVC 2017, 2026-12-01) | 1266 durum: 1152 geçti, 19'unda ikisi de hata verdi, 72 atlandı (çok çıkışlı ya da o an kapsam dışı işlemler), 23 başarısız → 3 `minreal` sınır durumu dışında hepsi düzeltildi (30–35). parfor: 340 çağrının tamamı seri sonuçla bit düzeyinde aynı. Hız: MATLAB'a göre 7–380 kat (`connect` + AP 380, `freqresp` 7–14). |
| 30 | `connect` ile `APs` | MATLAB tüm konumları **tek** `AnalysisPoint` bloğunda (`AnalysisPoints_`) toplar. Konumlar, vektör sinyaller açıldıktan sonra **metin olarak** sıralanır: `{'u','e'}` → `{'e','u'}`, 11 kanallı `u` → `u(1), u(10), u(11), u(2), …` (`extra` ile doğrulandı). Uygulandı. |
| 31 | `sys / k`, `k \ sys` | `sys * inv(k)`: `k` önce `sys` sınıfında statik modele çevrilir; `tf`'de payda k ile çarpılır (pay değişmez). Uygulandı. |
| 32 | `getBlockValue` | `tunableGain` için statik `ss` döner (Ts modelinki). Uygulandı. |
| 33 | `sumblk` | `tf` döner; `sumblk('e = r - y', n)` girişleri `r(1..n), y(1..n)` sırasıyla, D = `[I, −I]`. Uygulandı. |
| 34 | Blok kurucuları | `tunableGain(ad, ny, nu)` değeri 0, `tunableGain(ad, G)` değeri G; `AnalysisPoint(ad, N)` konumları `ad(1..N)`; `getValue` statik `ss`. `tf('s')`: Ts 0, `tf('z')`: Ts −1. Uygulandı. |
| 35 | `zpk` → `ss`, sıfırların bölümlere dağıtımı | İlk kural ("her sıfır, büyüklük sırasıyla ilk uyan kutba") `extra`'nın 70 durumunun 13'ünde MATLAB'dan farklı realizasyon verdi. Gerçek kural kutup güdümlü: kutuplar büyüklük sırasıyla gezilir; her bölüm sıralı sıfır listesinin başından alır. Gerçek kutup baştaki gerçek sıfırı alır; baştaki karmaşık çiftse sonraki gerçek kutupla "gerçek çift" bölümü kurar, yoksa sıfır listesinin başı yeniden gerçek olana dek bekler. Karmaşık kutup, kalanların yerleşebildiği ilk sıfırı alır; ikinci bir gerçek sıfırı yalnızca kalanlar başka türlü sığmıyorsa alır. Kaskad sırası bölümlerin kurulma sırasıdır (ayrıntı: `ctrl/src/ctrl_zpk.c` başlığı). 136 SISO referans durumunun hepsinde birebir aynı; 3807 rastgele modelde C ile Python referansı aynı. |
| 36 | `connect`'te AP konumu | Konum hem bir blok girişi hem bir blok çıkışı olmalı; dış giriş `r` üzerine konan AP için MATLAB hata verir: *The analysis location "r" must appear as both a block input and a block output.* Uygulandı. |
| 37 | `connect`'te iç sinyal giriş olarak | Bir blok çıkışıyla aynı adı taşıyan dış giriş **toplanarak** eklenir: o sinyali okuyan her blok girişi (blok çıkışı + dış giriş) alır. Aynı ad çıkış olarak istenirse **blok çıkışının kendisi** ölçülür (dış giriş eklenmeden). Durumlar korunur (`internal_u_as_input`: derece 3). C'de bir statik toplama bloğu ile uygulandı; A, B, C, D MATLAB ile aynı. |
| 38 | `ss(uss)`, `getBlockValue` | `ss(uss)` nominal değeri `ss` olarak verir (`getValue(uss)` ile aynı). `getBlockValue`: `AnalysisPoint` → birim matris, `ultidyn` → 0 (statik `ss`). Uygulandı. |

## 6. İş paketleri

| Paket | Durum |
|---|---|
| N0 Araç zinciri testi | **Geçti** (Win7 SP1, R2019b U9, MSVC 19.16 / VS2017, OpenMP 2.0, 2 çekirdek). LAPACK/BLAS sonuçları MATLAB ile aynı; OpenMP ve parfor bit düzeyinde aynı. |
| N1 Spesifikasyon | Bu doküman; N2 bulguları işlendi |
| N2 Referans paketi | **Üretildi** (995 durum, 1 betik hatası: `genss(A,B,C,D)`) |
| N3 C çekirdeği | **Tamam**: `ss`/`dss`, `tf`, `zpk`, dönüşümler, aritmetik, LFT (`genss`/`uss`), `connect`, `minreal`, sorgular. Linux referans karşılaştırması madde 28'de. |
| N4 MEX + doğrulama | **Çalıştırıldı** (madde 29). İkinci tur (`extra` dahil, 1358 durum): 1279 geçti, 20 hata-uyumlu, 48 atlandı, 11 FAIL (3'ü bilinen `minreal` sınır durumu, 8'i madde 30, 36, 37; hepsi düzeltildi). parfor 340/340 bit düzeyinde aynı. |

Açık maddeler (davranışı etkilemeyen ya da sınır durumlar):
1. Aynı kutupları paylaşan MIMO `zpk` gruplarında MATLAB'ın durum ölçeklemesi (durum sayısı ve G/Ç aynı).
2. `ss` → `zpk` ve `zpk +` sonuçlarında kök sırası (değerler aynı).
3. `ss` `minreal`'da 3 sınır durum (madde 26).
4. Aynı paydalı `tf` toplamında sadeleştirme yapılmadığı varsayıldı (test edilmedi); MIMO*SISO genişletmesi simetri ile varsayıldı.
5. (Kapandı) `AnalysisPoints_` konum sırası (madde 30) ve iç sinyalin giriş olması (madde 37).
6. (Kapandı) `zpk` → `ss` sıfır dağıtımı (madde 35): kural bulundu, Linux'ta tüm referans verisiyle aynı; 5. turdaki N4 ile MATLAB içinde de doğrulanacak. Uygunsuz (tanımlayıcı) iki `extra` durumunda realizasyon hâlâ farklı; tanımlayıcı modellerde yalnızca sınıf, boyut, derece ve G/Ç arandığı için açık sorun sayılmıyor.
