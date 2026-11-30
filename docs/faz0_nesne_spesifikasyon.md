# Faz0 Nesne — Spesifikasyon (N1)

Sürüm 1 · 2026-11-30 · durum: taslak; N2 referans sonuçlarıyla kesinleşecek.

Bu doküman, interior-point projesinin C kütüphanesinde (ctrl) hangi Control System ve Robust Control Toolbox nesnelerinin, hangi kurallarla destekleneceğini tanımlar. Analiz fonksiyonları (`hinfnorm`, `freqresp` vb.) bu adımın konusu değildir; onlar fonksiyon listesiyle Faz0b'de ele alınacak.

## 1. Kapsam

### 1.1 Nesneler

| Nesne | Durum | Not |
|---|---|---|
| `ss` | Destekleniyor | Sürekli ve ayrık zaman |
| `tf` | Destekleniyor | `tf('s')`, `tf('z',Ts)` dahil |
| `zpk` | Destekleniyor | `zpk('s')` dahil |
| `genss` | Destekleniyor | `connect` sonucu olarak veya `genss(A,B,C,D)` ile |
| `genmat` | Destekleniyor | `genss`'in `A`, `B`, `C`, `D` alanları |
| `tunableGain` | Destekleniyor | Skaler, çok kanallı ve birden fazla blok |
| `AnalysisPoint` | Destekleniyor | Blok olarak veya `connect`'in APs argümanıyla |
| `ultidyn` | Destekleniyor | Yalnız 1×1, varsayılan değerler (GainBounded, Bound=1); birden fazla blok olabilir |
| `uss` | Destekleniyor | `ultidyn` içeren modeller |
| `realp` | Altyapı hazır | Şu an kullanılmıyor; LFT yapısı destekliyor |
| `pid`, `dss`, `frd`, gecikmeler, model dizileri | Kapsam dışı | — |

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

### 3.2 Mevcut API (`ctrl/include/ctrl/ctrl_ss.h`)

| Grup | Fonksiyonlar |
|---|---|
| Oluşturma | `ctrl_ss_alloc/create/static/copy` |
| Aritmetik | `ctrl_ss_plus/minus/uminus/mtimes`, `ctrl_ss_scale_left/right`, `ctrl_ss_lmul/rmul`, `ctrl_ss_inv`, `ctrl_ss_mpower` |
| Birleştirme ve indeksleme | `ctrl_ss_append/horzcat/vertcat/subsys` |
| Bağlama | `ctrl_ss_icon`, `ctrl_ss_feedback`, `ctrl_ss_series`, `ctrl_ss_parallel`, `ctrl_ss_lft` |
| Yapı | `ctrl_ss_sminreal` |
| Değerlendirme | `ctrl_ss_evalfr`, `ctrl_ss_freqresp` |

`ctrl_ss_icon` genel statik bağlantıdır: `uP = M yP + N v`, `z = Q yP + R v`. `feedback`, `lft`, `parallel` ve ileride `connect` bunun üzerine kurulur.

Sıradaki API'ler:
- `ctrl_tf`, `ctrl_zpk` ve aralarındaki dönüşümler,
- `ctrl_lft` (`genss`/`uss`/`genmat`) ve blok değerleri,
- `connect` planı (indeks tabanlı),
- `minreal`.

## 4. Doğrulama

| Araç | Ne yapar | Nerede |
|---|---|---|
| N0 `matlab/n0/ip_n0_run.m` | VS2017 + R2019b ile MEX derleme, LAPACK/BLAS, OpenMP ve parfor testi; rapor yazar | Sizin makineniz |
| N2 `matlab/ref/ip_ref_run.m` | Rastgele sistemlerle (sizin modelleriniz değil) MATLAB davranışını `.mat` dosyalarına kaydeder | Sizin makineniz |
| `tests/c/test_ss.c` | Her işlemi frekans yanıtıyla doğrular; durum sırası, hata yolları, arena; 8 iş parçacıklı bit düzeyinde aynılık | Linux (gcc, ASan/UBSan, TSan) |
| `tests/py/ref_check.py` | N2 durumlarını C kütüphanesine yeniden oynatır; yapı, giriş-çıkış ve realizasyonu karşılaştırır | Linux |

Kabul ölçütleri:

| Ölçülen | Eşik |
|---|---|
| Sınıf, boyut, durum sayısı, durum sırası, adlar | Birebir aynı |
| Doğrudan kurulan ve bağlanan `ss` matrisleri | ≤ 1e-12 bağıl |
| Giriş-çıkış davranışı (frekans yanıtı) | ≤ 1e-9 bağıl (hedef 1e-12) |
| Hata davranışı | MATLAB hata veriyorsa C de hata döndürür |
| Çok iş parçacıklı çalışma | Bit düzeyinde aynı sonuç |

## 5. N2 ile netleşecek varsayımlar

Mevcut C kodu aşağıdaki varsayımlarla yazıldı. Octave control paketiyle üretilen referanslarda desteklenen 141 `ss` durumunun tamamı yapı, giriş-çıkış ve matris elemanı bazında tuttu. Kesin hüküm R2019b çıktılarıyla verilecek.

1. `a*b`'nin durum sırası `[xa; xb]`, A matrisi `[Aa, Ba*Cb; 0, Ab]`.
2. `uminus` C ve D'yi negatif yapar; `k*sys` C ve D'yi, `sys*k` ise B ve D'yi ölçekler.
3. `sys^k` soldan birikimli hesaplanır: `((sys*sys)*sys)…`
4. `sys(i,j)` tüm durumları korur, sadeleştirme yapmaz.
5. SISO ile MIMO arasındaki skaler genişletme. Henüz uygulanmadı; MATLAB sonucu bekleniyor.
6. `Ts=0` olan statik kazancın ayrık sistemlerle birleşmesi.
7. Kesin uygun (strictly proper) bir `ss`'in `inv`'i. Octave bir tanımlayıcı (descriptor) model döndürüyor; MATLAB'ın davranışı bekleniyor.
8. `tf` katsayılarının normalizasyonu ve eşit uzunluğa doldurulması.
9. `ss(tf)` ve `ss(zpk)` gerçeklemesi (K-4).
10. `connect`'in `Simplify` davranışı (kullanılmayan durumların elenmesi).
11. `getLFTModel` çıktı biçimi ve `genss` blok kanal sırası.
12. LTI nesnelerinde `length` ve `numel` değerleri.
13. `minreal`'in varsayılan toleransı ve sınırdaki kararları.

## 6. İş paketleri

| Paket | Durum |
|---|---|
| N0 Araç zinciri testi | Hazır; sizin çalıştırmanızı bekliyor |
| N1 Spesifikasyon | Bu doküman (taslak) |
| N2 Referans paketi | Hazır; sizin çalıştırmanızı bekliyor |
| N3 C çekirdeği | `ss` katmanı tamam ve testli; sırada `tf`/`zpk`, LFT (`genss`/`uss`), `connect`, `minreal` |
| N4 MEX + doğrulama | N3'ten sonra |
