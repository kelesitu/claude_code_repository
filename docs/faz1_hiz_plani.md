# Faz1 hız ve kapsam planı

Durum: onaylandı (19.12.2026), uygulanıyor.

## Amaç ve kabul ölçütleri

- **Doğruluk:** üretilen C, MATLAB ile bit bit aynı sonuç verir. Bugünkü bilinen istisnalar (belgelenmiş ULP farkları) dışında hiçbir takımda geriye gidiş olmaz. Tipli ve tipsiz kod aynı sonucu verir.
- **Hız (hedef):** Coder'ın derleyebildiği fonksiyonlarda dönüştürülen kodun süresi ("code" sütunu) Coder'a eşit ya da altında. Control çağrılarında ara katmanın ek yükü, çekirdek süresinin küçük bir kesri.
- **Davranış:** MATLAB'da çalışan her girdi C'de de çalışır. Coder'ın reddettiği biçimler (sınıfı çalışma anında değişen değişkenler, hücre/metin ağırlıklı kod, model nesneleri) genel gövdede MATLAB gibi çalışmaya devam eder.

Başlangıç noktası (19.12.2026 Windows raporu, Coder'ın derlediği 19 fonksiyon, çağrı başına toplam): MATLAB 39 266 µs, bizim C 4 446 µs, Coder 2 571 µs. Fark 17.12'deki 3,3 kattan 1,7 kata indi.

## Çalışma düzeni

- **A. Aşama başına tek onay.** Her aşama kabul ölçütleriyle başlar, sonunda commit ve kısa rapor verilir. Ara durumlarda yalnızca gerçek bir karar ya da engel için durulur.
- **B. Windows'ta tek komut.** `ip_tum_testler` şu testleri sırayla çalıştırır ve raporları tek bir zip dosyasında toplar: `ipc_mex_test`, `ip_hiz_dogruluk`, `ipc_ctrl_test`, gerekli `ip_ref_run` probları. Yüklenecek tek dosya `matlab/faz1/out/tum_raporlar.zip`.
- **C. Paralel Linux testleri.** 4 çekirdekte tam regresyon yaklaşık 9 dakikadan 4 dakikaya iner. Küçük değişikliklerden sonra 1 dakikalık hızlı alt küme, aşama sonunda tam takım çalışır. Testler kabuk süreçleri olduğu için token harcamaz; yalnızca özet satırlar okunur.
- **D. Ölçüme göre sıralama.** `ip_karsilastir` çağrılan her MATLAB/Control fonksiyonu için toplam süreyi döker. Dökümde yalnızca fonksiyon adları ve süreler bulunur. Hız işinde önce amaç fonksiyonunda en çok süre alan fonksiyonlar ele alınır.

## Aşama 0: altyapı ve açık farklar (küçük)

1. B, C ve D araçları.
2. 19.12 raporlarındaki 8 `ipc_mex` farkı. `ref_donustur.mat` ile çözülecekler:
   - `dilim` {245}: int16 ile char karışımında sınıf kuralı;
   - `ewfn`/5 ve `ewmat`/5: 1 ulp;
   - `ewsum`: boyut;
   - `optset`: Optimization Toolbox kurulu MATLAB'da `optimset` alan listesi.
3. `ref_temel3.mat` analizi: derece fonksiyonları, `sinpi`/`cospi`, karmaşık `expm1`/üs, özel değerler. Bu analiz km_trig'deki 1–2 ulp farkları da kapsar.
4. Ölçümde bulunan eksik: `a * b`'de hangi tarafın skaler olduğu bilinmeyince dönüştürücü sol tarafı skaler varsayıyor. Bu yüzden `x.^2 * w` tek döngüye alınamıyor.

**Durum (18.12):** Linux tarafı bitti, Windows koşusu (19.12) geldi; sonuçlar aşağıda.
- B: `ip_tum_testler` yazıldı. `ip_ref_run('temel4')` probu eklendi: C tablolarındaki her adın `exist` sonucu, fazla girdi/çıktı hata kimlikleri, gerçel × karmaşık matris çarpımları.
- C: paralel regresyon yaklaşık 3 dakika.
- D: `ip_karsilastir` ('Profil') ve `ip_hiz_dogruluk` her MATLAB/Control fonksiyonunun süresini döker (`mrt_prof.c`, `<ad>_c('__ipc_fprof__')`).
- 2: `optset` düzeldi.
  - `dilim` {245} karmaşık tamsayı gerektiriyor, 3b'ye kaldı.
  - `ewsum` {76} hata kimliği temel4 verisini bekliyor.
  - `ewsum`/5 yalnızca Linux LAPACK'te 3 ulp veriyor; Windows'ta eşit.
- 3: temel3'teki 32 farkın hepsi kapandı.
  - Kapananlar: karmaşık çarpma/bölme/üs/log/log1p/sqrt/exp/abs özel değerleri, `sind`/`sinpi` sıfır işareti, `trapz`.
  - `sinpi`/`cospi` artık doğru yuvarlanmış sonuç veriyor. MATLAB bazı noktalarda 4 ulp sapıyor; denetimde bu iki fonksiyona 4 ulp izin verildi.
- 4: tamam (commit 279fd3e).

**Durum (19.12, Windows raporu sonrası):** Aşama 0 kapandı.
- Linux regresyonu (run 9): taban değerlerle aynı; dönüştürücü listesi 137/4 → 138/3. ASan temiz.
- `ipc_mex`: 135 aynı, 6 fark.
  - `ewmat`/5 (`norm(v,'fro')` 1 ulp): MATLAB vektör normunu kareler toplamının kökü olarak alıyor (ölçekli toplam değil). Düzeldi; taşma/alttaşma sınırında eski ölçekli yola düşüyor.
  - `ewsum`/5 ve `ewsum`/2 {76}: anonim fonksiyon gövdesi (çağrı olmayan ifade) birden çok çıktıyla çağrılınca MATLAB `MATLAB:maxlhs` veriyor. Düzeldi.
  - `ewfn`/5 {40}: MATLAB'ın single `atan2` sonucu doğru yuvarlanmamış (1–2 single ulp). Kabul edilen istisna.
  - `dilim`/4 ve `dilim`/2 {245}: karmaşık tamsayı gerektiriyor, 3b'de.
- temel4 (98 durum): hepsi geçiyor.
  - MATLAB'ın içine gömülü fonksiyonları (`exist` = 5; 251 ad, `mrt_mlbuiltin.h`) fazla çıktı/girdide `MATLAB:maxlhs` / `MATLAB:maxrhs`, .m fonksiyonları `MATLAB:TooManyOutputs` / `TooManyInputs` veriyor. Bu kural `mrt_error` içinde, çağrılan fonksiyona göre uygulanıyor; `error`, `assert`, `rethrow` ve dönüştürülmüş kodun kendi girdi/çıktı denetimi kimliği değiştirmiyor.
  - `numel(A, i1, i2, ...)` eski sözdizimi eklendi.
- Hız (Windows'ta malloc pahalı):
  - struct alan adları havuzdan alınıyor: `optimset` Linux'ta 20,4 → 13,4 µs.
  - `interp1` tek çalışma alanıyla çalışıyor; gerçel double girdiler kopyalanmıyor, sonuç doğrudan çıktıya yazılıyor. `km_ara1` Linux'ta 112 → 72 µs (`interp1` 44,7 → 10,7 µs; `spline` 7,6 → 2,9 µs). Sonuçlar bit düzeyinde aynı.
  - `km_rasgele`: 986 µs'nin 820 µs'si MATLAB'ın rastgele akımına geri yazma. Hızlı yol (global akımın `State` özelliği) Windows'ta devreye girmiyor olabilir. Gateway profili artık okuma/yazma sayılarını, kipini ve rng'ye düşme nedenini veriyor; `ip_hiz_dogruluk` raporu bunları yazıyor. Bir sonraki Windows raporunda nedene göre düzeltilecek. (Coder MEX MATLAB'ın akımıyla eşitlemediği için 60 µs, ama 3 alanda farklı.)

## Aşama 1: Control hızlı yolları (büyük)

Ölçüm (4 durumlu model, `ss` + `freqresp` + `max(abs)`, 10 nokta): çağrı başına yaklaşık 44 µs. Bu sürenin %78'i ara katmanda (MATLAB dilinde yazılıp genel gövdeye çevrilen glue); `ss(A,B,C,D)` tek başına %57, frekans yanıtı çekirdeği %2,5.

- **Kapsam:** üzerinde çalıştığımız Control/Robust fonksiyonlarının hepsi (72 fonksiyon) ve model işlemleri:
  - oluşturma: `ss`, `tf`, `zpk`, `genss`, `uss`, gecikmeli modeller;
  - işleçler ve bağlantılar: `+ - * \ /`, `feedback`, `series`, `parallel`, `connect`, `append`, `lft`;
  - indeksleme: `sys(i,j)`, özellik okuma/yazma;
  - frekans: `freqresp`, `evalfr`, `bode`, `sigma`;
  - zaman: `step`, `impulse`, `lsim`, `initial`, `stepinfo`;
  - kararlılık ve paylar: `margin`, `allmargin`, `getPeakGain`, `norm`, `pole`, `zero`, `dcgain`;
  - dönüşümler: `c2d`, `d2c`, `minreal`, `pade`;
  - robust: `mussv`, `robstab`, `diskmargin`, `loopsens`.
- **Yöntem:** `mrt__ctrl_fn` içine elle yazılmış bir C dağıtıcı. Yaygın çağrı biçimleri ara katmanı atlayıp doğrudan Control C çekirdeğini çağırır ve model nesnesini doğrudan kurar. Ad gibi ek bilgiler gerektiğinde kurulur. Seçenekli ya da alışılmadık biçimler eskisi gibi ara katmandan geçer.
- **Doğrulama:** N4/ref_obj (4247 alan) ve `ipc_ctrl_test` sonuçları aynı kalır. Yeni ölçüm: fonksiyon başına çağrı ek yükü, 10 ve 500 noktada.

**Durum (19.12):** Linux tarafı bitti, Windows koşusu bekleniyor.
- `mrt/src/mrt_ctrlfast.c`: `mrt__ctrl_fn` ve özellik okuma (`mrt__obj_get`) önce bu dağıtıcıya bakar. Tanımadığı biçimde `MRT_CF_NO` döner ve çağrı eskisi gibi ara katmana gider. `mrt_ctrlfast_set(0)` hızlı yolu kapatır (karşılaştırma için).
- Hızlı yoldaki biçimler (gecikmesiz `ss`/`tf`/`zpk`, adlar dahil):
  - oluşturma: `ss(A,B,C,D[,Ts])`, `tf(num,den[,Ts])`, `zpk(z,p,k[,Ts])`, sınıf dönüşümleri;
  - işleçler: `+ - *`, `^`, tekli eksi, `inv`, `series`, `parallel`, `feedback`, `[ , ]`, `[ ; ]`, `append`, `blkdiag`, `sys(i,j)`;
  - sorgular: `size`/`length`/`numel`/`ndims`/`isempty`, `Ts`, `A`–`E`, `Numerator`/`Denominator`, `Z`/`P`/`K`, `ssdata`/`tfdata`/`zpkdata`, `order`, `isstable`, `isproper`;
  - analiz: `freqresp`, `evalfr`, `sigma`, `step`, `stepinfo`, `pole`, `zero`, `tzero`, `damp`, `dcgain`, `norm`, `getPeakGain`, `getGainCrossover`, `margin`, `allmargin`, `bandwidth`, `minreal`, `c2d`, `d2c`.
- Ara katmanda kalanlar: seçenekli ya da alışılmadık biçimler, gecikmeli modeller, `genss`/`uss`, `connect`, `lft`, `pade` ve robust fonksiyonlar. Robust fonksiyonlarda süre hesaptadır; ara katmanın payı küçüktür.
- Ölçüm (4 durumlu SISO, çağrı başına):

  | Ölçüm | Önce | Sonra |
  |---|---|---|
  | `ss` + `freqresp` (10 nokta) | 44,5 µs | 5,4 µs |
  | `tf` + `*` + `feedback` + `freqresp` | 139,6 µs | 11,1 µs |
  | `ss` + `stepinfo` | 142 µs | 94 µs |

  `stepinfo`'nun kalan 89 µs'i hesaptır: kesin adım yanıtı, her yarılama adımı için ayrı `expm`. MATLAB'ın ızgara yönteminden daha doğrudur; Coder `stepinfo`'yu desteklemez.
- Doğrulama:
  - hızlı yol açık ve kapalı, bit bit karşılaştırma: 980 rastgele vaka (`ss`/`tf`/`zpk`, adlı ve adsız, iki tohum), 0 fark;
  - karşılaştırma testi: `tests/ctrlfast/build.sh`, ardından `python3 tests/py/ctrlfast_check.py build/ctrlfast/gen.so`;
  - ASan: 84 vaka, bellek hatası yok;
  - tam regresyon önceki koşuyla aynı (ref_obj 4247/0).
- Karşılaştırma bir ara katman hatası buldu: `ss(A,B,C,D,'InputName','u')` hata veriyordu. `ctrl_call.m` artık yalnızca verilen adı yazar.
- `bode`, `impulse`, `lsim`, `initial` 72 fonksiyonun içinde yok, C'de karşılıkları da yok. Eklenmeleri için MATLAB referans verisi gerekir.

## Aşama 2: dizi tip çıkarımı, double (büyük)

Tip modeli Coder'ınkiyle aynı: sınıf, gerçel/karmaşık ve boyut (skaler, sabit m×n ya da çalışma anında değişen). Tip her deyimde ayrı izlenir; kodda görünen tip değişimleri derlemede çözülür.

- **2a. Gerçel double diziler.**
  - Düz arabellek (Coder'ın emxArray'i gibi: veri, boyut, kapasite). Başvuru sayacı ve çalışma anında sınıf denetimi yok; döngüde yer yeniden kullanılır.
  - Boyutu kanıtlanan küçük diziler yığıtta durur.
  - Dağıtıcı girdinin sınıfına ve gerektiğinde boyutuna (1×1 gibi) göre sürüm seçer. Sürüm katmanları: boyuta özel → boyutu serbest tipli → genel gövde.

  **Durum 2a (19.12):** Linux tarafı bitti, Windows koşusu bekleniyor. Düz arabelleğe geçiş yerine ölçümde ağır çıkan yollar satır içi hızlandırıldı. Gerçel double dizi değeri kutulu kalıyor (başvuru sayacı, havuz); tipli kod bu dizilerde sınıf denetimi yapmadan veriye doğrudan erişiyor. Tam düz arabellek gerektiği ölçüldüğünde 2c'de ele alınacak.
  - **Parametre skaler sürümü (`p_`):** bir girdi yalnızca skaler gibi kullanılıyorsa (dizi indeksi, `numel`/`size` girdisi, döngü aralığı, `x(...) =` sol yanı değilse) fonksiyonun bu girdiyi C `double` alan ek bir sürümü üretilir. Dağıtıcı sırası: `p_` → tipli → genel gövde. Dönüştürülmüş bir fonksiyonu çağıran fonksiyonda, çağrılanın skaler varsaydığı girdiler de hesaba katılır.
  - **Skaler sürümlerden geri dönüş:** saf yerel fonksiyonların skaler sürümü (`s..._`) bir koşul tutmadığında (ör. `sqrt` negatif girdi, `^` karmaşık sonuç) `MRT_G_SVBAIL` döner; çağıran tipli kod o deyimi genel gövdeden yeniden çalıştırır. Böylece yerel fonksiyon çağıran döngüler kutulamadan C çağrısı olarak kalıyor. Saflık: görüntüleme, `fprintf` gibi yan etkili çağrılar ve tanımsız adlar yok.
  - **Yalnız döngüde kullanılan döngü değişkenleri** döngüden sonra okunmuyorsa kutulanmıyor.
  - **Yeni satır içi yollar:** `a:b` (tamsayı başlangıç, adım 1), `x(i)` / `x(i,j)` okuma (tipli `D`), `max`/`min` skaler, `zeros`/`ones` (C boyutlarıyla ve `size(x)` ile), `s.f` tek alan okuma, `a' * b` (kopya almadan, `mtimes` ile bit bit aynı `dgemm` çağrısı), sonuna ekleme `y(end+1) = v` (kapasiteyi kayıtlı tutan büyütme, ilk ekleme doğrudan 1×1).
  - **Deopt noktaları** aynı deyim ve tür için yeniden kullanılıyor (kg'de 85 → 48).
  - Ölçüm (`tests/bench2a`, 11 çekirdek, tek iş parçacığı, Linux, düz C ile oran; küçük olan iyi):

    | Çekirdek | Başta (n=10) | Şimdi (n=10) | Şimdi (n=100) |
    |---|---|---|---|
    | skaler döngüde ağırlıklı kareler toplamı | 26,2 | 11,6 | 6,0 |
    | en küçük kareler artığı `A*x-b` | 4,2 | 1,4 | 0,3 |
    | eleman eleman ifade + indirgeme | 1,6 | 1,5 | 1,1 |
    | birinci derece özyineleme (önceden ayrılmış vektör) | 13,4 | 8,6 | 4,6 |
    | ridge normal denklemleri | 5,5 | 4,8 | 0,5 |
    | struct parametreli amaç | 28,8 | 20,1 | 5,0 |
    | döngüde yerel fonksiyon çağrısı | 123,7 | 6,0 | 4,1 |
    | iç içe döngüyle matris gezme | 5,4 | 3,7 | 2,7 |
    | döngüde sona ekleyerek büyüyen vektör | 22,7 | 2,8 | 6,1 |
    | kayan pencere toplamı | 42,6 | 6,2 | 6,7 |
    | vektör işlemleri + gradyan çıktısı | 15,7 | 7,9 | 2,4 |
    | toplam | 7,4 | 4,4 | 0,5 |

    n=100'de `A*x-b` ve ridge düz C'den hızlı: düz C saf döngü, bizimki BLAS/LAPACK. Döngüde yerel fonksiyon çağrısı n=100'de 117 → 4,1; kayan pencere 45 → 6,7.
  - Doğrulama: tam regresyon önceki koşuyla aynı (rt 5377/8, ro 4247/0, rr 933/0, t2 377/3, t3 78/0, dn 138/3, km 1374/295, kg 1740/2; tüm FAIL'ler önceden var olanlar). Geri dönüş, `zeros`/`ones` ve büyütme uç durumları Octave ile bit bit aynı (karmaşık sonuçlar ve hata kimlikleri dahil). ASan: hata ve sızıntı yok.
  - Sonraya kalanlar: tamsayı tipli döngü indeksleri; tipli alan okuma (`s.f` için `D`/`d` ve deopt); `movsum`, `norm`, `sum` için doğrudan skaler çekirdekler; büyütmede ekleme başına maliyet (n=1000'de düz C'nin 11 katı).
- **2b. Karmaşık double diziler.**
  - Gerçel ve sanal kısım yan yana (bugünkü düzen, Coder'ın `creal_T`'si ile aynı).
  - Dizi başına "şu an karmaşık" bayrağı, MATLAB'ın sanal kısmı sıfır olan sonucu gerçele çevirme kuralını korur.
  - Çarpma ve bölme mevcut MATLAB kurallı çekirdeklerden geçer.

  **Durum 2b (19.12):** Linux tarafı bitti. Windows koşusu (19.12 19:15) geldi:
  - doğruluk değişmedi (ESIT 3108, ULP4 106, YAKIN 39, FARKLI 0);
  - Coder'ın ürettiği fonksiyonlarda C/Coder süre oranı 1,78 → 1,57;
  - `km_rasgele` 889 → 376 µs;
  - `ewmat/2` farkı giderildi;
  - küçük `\` LAPACK'te kalıyor (satır içi LU, MATLAB ile bit bit aynılığı bozuyor).
  - **Karmaşık skalerler:** gerçel ya da karmaşık olabilen double skalerler kutulanmadan C'de (`mrt_z`: gerçel ve sanal kısım). Değişmezler, `i`/`j`, aritmetik, karşılaştırmalar ve eleman fonksiyonları kapsanıyor. Sanal kısım sıfır olunca değer MATLAB'daki gibi gerçele dönüyor.
  - **Karmaşık diziler:** tipli kodda gerçel ya da karmaşık olabilen double dizi tipi eklendi. Gerçel dizi tipiyle birleşince bu tipe geçiliyor. `x(k)` / `x(i,j)` okuma ve yazma satır içi; yazmada gerçele çevirme kuralı korunuyor.
  - **Karmaşık eleman eleman döngüler:** karmaşık yapraklı ifadeler tek C döngüsünde hesaplanıyor. Her eleman yerleşik fonksiyonlarla aynı formüllerden geçiyor; çarpma ve bölmenin NaN, Inf ve işaretli sıfır kuralları da dahil. Bir ara sonuç tümüyle gerçel çıkarsa işaretli sıfırlar kaybolabileceği için o deyim genel yoldan yeniden hesaplanıyor. Bu ifadelerin `sum`'ı da aynı döngüde.
  - **`polyval`:** gerçel katsayı vektöründe kopyasız Horner. İşlem sırası genel yolla aynı; 200 000 uç durumda bit bit aynı.
  - **Küçük matris işlemleri:** `*`, `\` ve `/` girdileri kopyalamadan okuyor. Gerçel×karmaşık çarpımın ara dizileri ve n ≤ 8 kare çözümlerin LAPACK çalışma dizileri yığıtta; diğer çalışma dizileri `calloc` yerine `malloc` ile ayrılıyor. BLAS/LAPACK çağrıları aynı kaldığı için sonuçlar değişmedi.
  - **2b başındaki düzeltmeler:**
    - `norm` vektörlerde MATLAB gibi doğru yuvarlanıyor;
    - `\`, `/`, `inv` iyi koşullu olduğu kanıtlanan matrislerde koşul sayısı tahminini atlıyor (sonuçlar ve uyarılar aynı);
    - MEX'te `rng` durumu MATLAB'ın genel akışına doğru aktarılıyor;
    - `km_kucukcoz`: küçük `A\b` (n = 3…20) zaman testi.
  - Ölçüm (`tests/bench2b`, 6 çekirdek, tek iş parçacığı, Linux, düz C ile oran; küçük olan iyi):

    | Çekirdek | Başta (n=10) | Şimdi (n=10) | Başta (n=100) | Şimdi (n=100) |
    |---|---|---|---|---|
    | frekans ızgarasında transfer fonksiyonu (karmaşık `polyval`) | 15,0 | 5,1 | 10,1 | 2,5 |
    | döngüde karmaşık skaler aritmetik | 74,2 | 2,5 | 73,1 | 2,3 |
    | karmaşık eleman eleman ifade (dB, faz) | 7,6 | 3,3 | 6,7 | 2,4 |
    | eleman eleman yazılan karmaşık dizi | 60,6 | 2,1 | 56,5 | 2,9 |
    | polinom kökleri | 1,6 | 1,5 | 1,6 | 1,6 |
    | karmaşık çözümle frekans yanıtı `C*((jwI-A)\B)` | 14,3 | 5,5 | 14,2 | 5,3 |
    | toplam | 11,5 | 3,4 | 17,0 | 4,4 |

    Frekans yanıtında kalan farkın çoğu iki kaynaktan geliyor. Birincisi LAPACK'in küçük matris çağrı yükü: MATLAB ile aynı sonuç için LAPACK'te kalındı. İkincisi boyut bilgisi: `abs(h)` ve `max` için `h`'nin skaler olduğu derlemede bilinmiyor.
  - Doğrulama:
    - tam regresyon önceki koşuyla aynı (rt 5377/8, ro 4247/0, rr 933/0, t2 377/3, t3 78/0, dn 138/3, km 1374/295, kg 1740/2; tüm FAIL'ler önceden var olanlar);
    - tipli ve genel derleme karşılaştırması (`tests/tipz`, `tests/py/tipz_check.py`; Inf, NaN ve işaretli sıfırlı rastgele girdiler) 3×1500 durumda 0 fark;
    - ASan: hata yok.
  - Sonraya kalanlar:
    - karmaşık dizi girdileri için dağıtıcıda ayrı tipli sürüm (şimdilik bu girdiler genel gövdeye gidiyor);
    - boyut çıkarımı (en azından skaler olduğu kanıtlanan dizi ifadeleri);
- **2c. Kapsamdaki fonksiyonların tipli sürümleri.** Language Fundamentals altında:
  - Matrices and Arrays (47 Coder fonksiyonu);
  - Operators and Elementary Operations: aritmetik, ilişkisel, mantıksal, bit işlemleri, küme işlemleri;
  - Loops and Conditional Statements.

  Tipli koddan çağrılınca kutulamadan düz arabellek üzerinde çalışırlar.

  **Durum 2c (19.12):** Linux tarafı bitti, Windows koşusu bekleniyor.
  - **Yerleşik fonksiyonlarda düz veri yolları** (gerçel double ve mantıksal):
    - `sum`/`prod` her boyutta, `any`/`all`, `cumsum`/`cumprod`, `diff`;
    - `circshift`, `permute`/`flip` türü yeniden düzenlemeler, `repmat`, `meshgrid`.
    Büyük sonuçlar sıfırlanmadan ayrılıyor; her eleman zaten yazıldığı için sonuç aynı (Coder da böyle). Eleman okuma, yazma ve kopyalama gerçel double için satır içi.
  - **İndirgemeler tek döngüde:**
    - eleman eleman ifadelerin `sum`, `prod`, `max`, `min`, `any`, `all`'ı ve `find(P, 1)`;
    - `[m, k] = max(E)` / `min(E)`: NaN atlanır, eşitlikte ilk indeks, hepsi NaN ise ilk eleman (MATLAB kuralı).
    Karşılaştırmalar ve `&`, `|`, `~` yalnız indirgeme içinde birleştiriliyor; MATLAB'da NaN'ın mantıksal işlemde hata vermesi böylece korunuyor. Anonim fonksiyon gövdelerinde tek çıktılı indirgemeler (`sum`, `prod`, `any`, `all`) de tek döngüde.
  - **Tipli üç indisli erişim:** `x(i, j, k)` okuma ve yazma satır içi.
  - **Adımlı dilim** `x(a:s:b)`: `x(end:-1:1)` ve `x(1:2:end)` gibi. İndis dizisi yapılmadan elemanlar toplanıyor. Hata, boş sonuç ve kesirli adım genel yoldan gidiyor.
  - Ölçüm (`tests/bench2c`, 8 çekirdek, tek iş parçacığı, Linux, düz C ile oran; küçük olan iyi; süreler gürültülü):

    | Çekirdek | Başta (n=10) | Şimdi (n=10) | Başta (n=100) | Şimdi (n=100) |
    |---|---|---|---|---|
    | karşılaştırma maskeleri, mantıksal indeks, `find`, `any`/`all` | 65,7 | 30,7 | 22,1 | 5,7 |
    | `diff`, `cumsum`, `prod`, `max` | 24,3 | 11,0 | 14,9 | 2,2 |
    | `zeros`/`ones`/`eye`, birleştirme, `repmat`, `reshape`, `flip`, `circshift` | 39,9 | 33,7 | 14,3 | 6,6 |
    | `sort` (indeksli), `unique`, `ismember` | 7,5 | 6,4 | 3,6 | 2,1 |
    | ızgaralar ve boyut boyunca toplamlar | 18,9 | 4,9 | 38,2 | 6,1 |
    | `if`/`elseif`, `mod`, `rem`, `floor`, `while` ile ikiye bölme | 0,8 | 1,3 | 3,9 | 3,9 |
    | `end`'li dilimler, ters çevirme, `sub2ind`/`ind2sub` | 131,7 | 88,9 | 21,1 | 9,1 |
    | indeksli `min`/`max` | 16,3 | 11,6 | 3,6 | 2,9 |
    | toplam | 13,1 | 6,9 | 27,2 | 5,0 |

    n=10'da kalan fark çoğunlukla küçük ara dizilerin ayrılması ve skaler girdili `sub2ind`/`ind2sub`'ın kutulanması. Linux'ta 80 KB üstü bloklarda glibc'nin yığın kırpması ızgara çekirdeğinin duvar saati süresini oynatıyor.
  - `km_aritmetik` (Linux) 34,0 → 27,6 µs. Kalan süre kütüphane `.m` fonksiyonlarında (`toeplitz`, `invhilb`, `hankel`, `isprime`, `primes`, `magic`, `hadamard`, `movsum`): Aşama 4.
  - Doğrulama:
    - tam regresyon önceki koşuyla aynı (rt 5377/8, ro 4247/0, rr 933/0, t2 377/3, t3 78/0, dn 138/3, km 1374/295, kg 1740/2; tüm FAIL'ler önceden var olanlar);
    - birleşik indirgemeler (`tests/tipz/zt_red.m`, `tests/py/red_check.py`): 20 çift, birleşik döngü ile yerleşik fonksiyon bit bit aynı; satır, sütun, matris, skaler ve boş girdilerde 3 tohum, 0 fark;
    - tipli ve genel derleme karşılaştırması (`tests/py/tipz_check.py`; üç indis ve adımlı dilim eklendi): 3 tohum, 0 fark;
    - ASan: rt, t2, t3, red/tipz karşılaştırmaları ve 8 çekirdek; hata yok.
  - Sonraya kalanlar:
    - skaler girdili `sub2ind`/`ind2sub` için tipli sürüm;
    - `sort`: NaN'ları önce ayırıp (değer, indeks) çiftlerinde kararlı sıralama (aynı permütasyon);
    - adımlı dilimin eleman eleman döngüye kopyasız girmesi (şimdilik kopya);
    - küçük n'de ara dizi ayırma maliyeti (oluşturma ve birleştirme).

## Aşama 3: diğer veri tipleri (büyük)

Data Types başlığı; Dates and Time, Categorical Arrays ve Timetables hariç.

- **3a. logical diziler:** maskeler, mantıksal indeksleme, `any`, `all`, `find`.
- **3b. single ve tamsayılar** (int8…uint64): MATLAB'ın yuvarlama, doyma ve karışık sınıf kuralları, Coder gibi satır içi. Bit işlemleri de bu aşamada.
- **3c. char ve string:**
  - char dizileri tipli;
  - string sınıfı yeni: çalışma kitaplığında yeni değer sınıfı, dönüştürücüde `"..."` değişmezi, string fonksiyonlarının string girdileri;
  - eksik Coder fonksiyonları: `string`, `convertCharsToStrings`.
- **3d. struct:** alan listesi derlemede bilinen yapılar sabit yerleşimle tutulur, alan erişimi sabit konumdan yapılır. Yapı dizileri de bu aşamada.
- **3e. cell:**
  - aynı tipte elemanlı hücre dizileri tipli;
  - karışık elemanlı olanlar Coder'daki gibi alan benzeri;
  - `varargin`/`varargout`.
- **3f. fonksiyon tutamaçları:** hedefi derlemede bilinen tutamaç çağrısı doğrudan C çağrısı olur.
- **3g. table** (R2019b listesinde 19 Coder fonksiyonu, 11'i eksik: `table`, `array2table`, `cell2table`, `struct2table`, `table2array`, `table2cell`, `table2struct`, `height`, `width`, ayrıca tablo yöntemleri olarak `sortrows`, `union`, `intersect`): kullanıcı kararına bağlı (aşağıya bakın).

## Aşama 4: oluşturduğumuz diğer fonksiyonlar (orta)

Mathematics başlığındaki fonksiyonlar ve kütüphane `.m` dosyaları aynı tipli düz arabellek arayüzüne alınır:
- doğrusal cebir, ara değer bulma, Fourier, ODE, optimizasyon, integral, polinomlar, temel matematik, rastgele sayılar;
- sık çağrılan kütüphane `.m` fonksiyonları, `.m` ile bit bit aynı olacak şekilde elle C'ye taşınır (ode45'te yapıldığı gibi).

Bilinen sınır maliyeti: `km_rasgele`'de MATLAB'ın rastgele sayı durumunu MEX sınırında geri yazmak çağrı başına yaklaşık 820 µs (19.12). Nedeni yeni profil alanlarıyla bir sonraki Windows raporunda görülecek (Aşama 0 durumuna bakın). Faz2'de bu maliyet ortadan kalkar.

## Her aşamada doğrulama

- **Linux:** ref_temel, ref_obj, rasgele, temel2, temel3, dönüştürücü listesi, km ve kg takımları; tipli, tipsiz ve katı kiplerde; ASan; dönüştürücü değişiklikleri için eski/yeni dönüştürücüyü bit bit karşılaştıran `gt_` denemeleri.
- **Yeni ölçüm vakaları:** uymayan boyut ve sınıf (dağıtıcı ve genel gövde yavaşlamamalı).
- **Windows:** aşama sonunda `ip_tum_testler`.

## Sıra

0 → 1 → 2a → 2b → 2c → 3a → 3b → 3d → 3e → 3c → 3f → 4 → (3g, karara bağlı) → Faz2.

Control hızlı yolları en büyük ölçülen kazanç olduğu için başta. 3c'deki string sınıfı yeni bir değer sınıfı gerektirdiği için yapı ve hücrelerden sonra.

## Kullanıcı kararları

1. **table:** kodunuz table kullanıyor mu? Kullanmıyorsa 3g sona kalır. Coder'ın R2019b'deki table desteğini (mathworks.com'a erişemediğim için) doğrulayamadım; listede işaretli olması sayfada "C/C++ Code Generation" bölümü olduğunu gösteriyor.
2. **Hız hedefi:** "code" süresinde Coder'a eşitlik yeterli mi?
