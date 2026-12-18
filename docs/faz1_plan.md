# Faz1 — MATLAB → C dönüştürücü: plan ve durum

Amaç: amaç ve kısıt fonksiyonlarınızı (MATLAB kodu) C'ye çevirip MEX olarak derlemek. Kodunuz bu depoya hiç gelmiyor. Her adımı sizin makinenizde çalışan araçlar yapıyor; depoya yalnızca kodunuzdan bağımsız raporlar geliyor.

## Sizin verdiğiniz bilgiler (10.12.2026)

- **Model boyutları:** durum sayıları değişiyor.
- **Frekans ızgarası:** 100 ile 1000 arası nokta.
- **Değerlendirme süresi:** amaç fonksiyonunun yapısına bağlı.
- **Ortak hesaplar:** amaç ve kısıt fonksiyonları bazen aynı sonuçları hesaplıyor, bazen farklı.
- **Paylaşılan durum:** fonksiyonlar arasında `persistent` ya da benzeri bir değişken yok.
- **Kullanılan fonksiyonlar:** toolbox fonksiyonlarının yanında genel MATLAB matematik fonksiyonları da kullanılıyor.
- **Envanter:** MATLAB'ın temel dil fonksiyonları envanterde kesin olarak belirlenmeli; tahmin yapılmamalı.
- **Sıra (10.12.2026, sizin öneriniz):** kendi kodunuzun envanteri şimdilik gerekmiyor. Önce MATLAB'ın temel fonksiyonlarının hepsinin C'de MATLAB gibi çalıştığı denetlenecek. Sonra Control/Robust ve temel fonksiyonlarla benim yazacağım örnek amaç ve kısıt fonksiyonlarında MATLAB ile C'nin uyumu sınanacak.

## Adımlar

| # | Adım | Durum |
|---|---|---|
| 1 | MATLAB ayrıştırıcısı (dönüştürücünün ön ucu) ve kod envanteri aracı `ip_envanter` | Yazıldı. Envanter, kodunuz hazır olduğunda son denetim olarak kullanılacak (isteğe bağlı) |
| 2 | Temel fonksiyon ve dil kapsamı listesi ([faz1_temel_liste.md](faz1_temel_liste.md)) ve MATLAB ölçümü `ip_ref_run('temel')` | Referans alındı: `matlab/ref/out/ref_temel.mat` (5388 vaka) |
| 3 | C çalışma kütüphanesi: MATLAB değer türü (sınıf, boyut, karmaşıklık) ve listedeki fonksiyonlar; Linux'ta referansa karşı, sonra N4 | Rastgele sayılar dışında tamam. Linux'ta 5374 vaka MATLAB ile aynı, 11 bilinen fark (aşağıda), 3 vaka anonim fonksiyon içerdiği için dönüştürücüyü bekliyor |
| 4 | Dönüştürücü: dil yapılarını kapsayan deneme fonksiyonları C'ye çevrilip MATLAB ile karşılaştırılır | `ipc_c` ve MEX derleyicisi `ipc_build` yazıldı. MATLAB referansına (`ref_donustur.mat`) karşı 103 vakanın 103'ü aynı. Language Fundamentals deneme takımı (`matlab/code_generation/temel`) dönüştürülüp MATLAB'a karşı denetlendi: 1251 alanın hepsi aynı (aşağıda). Control/Robust modelleri C'de nesne olarak çalışıyor (aşağıda) |
| 5 | Örnek amaç ve kısıt fonksiyonları (benim yazdığım): MATLAB ile C'nin değerleri, sayısal türev tutarlılığı, süre, parfor | İlk takım yazıldı (`tests/m/conv_ctrl`, `ipc_ctrl_test`); MATLAB koşunuzu bekliyor |
| 6 | Faz2: interior-point çözücü | |

## Adım 1: kod envanteri

### Dosyalar

| Dosya | İş |
|---|---|
| `matlab/faz1/ipc_lex.m` | MATLAB'ın sözcük kuralları. Devrik işareti ile metin ayrımını, `[]` ve `{}` içinde boşlukla eleman ayırmayı, dizin içindeki `end`'i, komut sözdizimini (`hold on`), blok yorumları ve `...` ile devam eden satırları ele alır. |
| `matlab/faz1/ipc_parse.m` | Sözdizim ağacını MATLAB'ın işleç öncelikleriyle kurar. Dönüştürücünün ön ucu da bu olacak. |
| `matlab/faz1/ipc_scope.m` | Değişkenleri ve çağrıları ayırır. Bunu MATLAB'ın kendi kuralıyla yapar: fonksiyon bir adı herhangi bir yerde atıyorsa o ad değişkendir, atamıyorsa çağrıdır. Dil yapılarını da sayar. |
| `matlab/faz1/ipc_kelime.m` | Rapora yazılabilecek seçenek ve özellik sözcüklerinin listesi (`'descend'`, `'InputName'`, `.A`, ...). |
| `matlab/faz1/ip_envanter.m` | Sürücü: tarar, adları MATLAB'a çözdürür, çapraz denetimleri yapar ve raporu yazar. |
| `tests/m/test_ipc_parse.m`, `tests/m/test_ip_envanter.m` | Octave/MATLAB testleri. |

### Kesinlik

- **Çağrı mı, değişken mi:** her adı MATLAB'ın statik kuralıyla ayırıyoruz; adı bir fonksiyonun içinde atanıyorsa değişken, atanmıyorsa çağrıdır.
- **Fonksiyonun kaynağı:** her çağrının nereden geldiğini, dosya bağlamında `which(ad, 'in', dosya)` ile MATLAB'ın kendisine soruyoruz. Sonuç şu gruplardan biri olur:
  - yerleşik fonksiyon (alt klasörüyle: `elfun`, `matfun`, `datafun`, ...);
  - MATLAB;
  - Control;
  - Robust;
  - başka bir araç kutusu;
  - bu depo;
  - sizin fonksiyonunuz.
- **Aşırı yükleme:** `which(ad, '-all')` aynı adın başka gruplardaki tanımlarını da gösterir. Örneğin `norm` hem MATLAB'da hem Control'de tanımlı.
- **Çapraz denetim:** MATLAB'ın kendi çağrı listesi (`getcallinfo`) ile tarayıcının listesi satır satır kıyaslanır; fark varsa raporda görünür. `checkcode` ileti kimlikleri de rapora eklenir.
- **Çalıştırma (isteğe bağlı):** profiler ile (`profile -detail builtin`) kullanıcı kodundan gerçekten çağrılan MATLAB/toolbox fonksiyonları listelenir. Aşırı yüklenmiş yöntemler burada çalışma anında çözülür. Çağrı sayıları ve süreler de raporlanır.
- **Doğrulama:**
  - 51 zor örnek tam biçimiyle doğrulanıyor.
  - Rastgele ifadelerde, ifadenin metni ile ayrıştırılmış ve tam parantezlenmiş hali `eval` ile aynı değeri vermeli.
  - Depodaki bütün .m dosyaları (76 dosya, yaklaşık 17,6 bin satır) ayrıştırılıp geri yazıldığında aynı metni vermeli.

### Gizlilik

Rapor ve `.mat` dosyası yalnızca şunları içerir:
- dil yapıları;
- MATLAB ve toolbox fonksiyonlarının adları ve çağrı biçimleri;
- `ipc_kelime` listesindeki seçenek sözcükleri;
- satır numaraları.

Kodunuzdaki adlar şöyle görünür:

| Kodunuzda | Raporda |
|---|---|
| Dosyalar | `D01`, `D02`, ... |
| Kendi fonksiyonlarınız | `K01`, ... |
| MATLAB'ın çözemediği adlar | `B01`, ... |
| Değişken adları | yazılmaz |
| Listede olmayan alan adları | `<alan>` |
| Metinler | `<metin>` |
| 10'dan büyük ya da tam sayı olmayan sayılar | `sayi` |
| Kendi hata kimlikleriniz | yazılmaz |

`D`/`K`/`B` kodlarının gerçek adlarla eşleşmesi yalnızca `ip_envanter_dosyalar.txt` dosyasında durur. Bu dosya, yanlışlıkla yüklenmesin diye deponun dışına, ilk girdi dosyanızın yanına yazılır ve sizde kalır. `test_ip_envanter`, uydurma bir kod tabanındaki adların, metinlerin ve sayıların rapora ya da `.mat` dosyasına sızmadığını denetler.

### Çalıştırma

Depo kökünde:

```matlab
addpath matlab/faz1 matlab/ctrl
R = ip_envanter({'amac_dosyaniz', 'kisit_dosyaniz'});
```

İsteğe bağlı olarak süre ölçümü ve profil de alınabilir. Bunun için `x0`'ı ve fonksiyonları kendi çağırdığınız biçimde verin:

```matlab
R = ip_envanter({'amac_dosyaniz', 'kisit_dosyaniz'}, ...
    'Calistir', {@() amac_dosyaniz(x0), @() kisit_dosyaniz(x0)});
```

Yüklenecek dosyalar: `matlab/faz1/out/envanter.txt` ve `envanter.mat`. Yüklemeden önce `envanter.txt`'yi açıp içeriğine bakabilirsiniz. Eşleşme dosyası (`ip_envanter_dosyalar.txt`) ilk girdi dosyanızın yanında kalır; onu yüklemeyin.

## Tasarım için ilk notlar (2. adımda kesinleşecek)

- **Dinamik değerler:** durum sayıları değiştiği ve `minreal` x'e göre dereceyi değiştirebildiği için C tarafındaki değerlerin türü ve boyutları çalışma anında belirlenecek. Desteklenecek türler: double, karmaşık, mantıksal, char, struct, hücre ve model nesneleri. Anlamlar MATLAB'ınkiyle aynı olacak: örtük genişletme, `sqrt(-1)` ile karmaşığa geçiş, boş dizi kuralları.
- **Frekans ızgarası (100–1000 nokta):** frekans döngüleri ve 3-B frekans yanıtı dizileri doğrudan C çekirdeklerine gider. `mussv` ve `freqresp` gibi işlemler tek çağrıda bütün ızgarayı işler (Faz0b ölçümleri: 400 frekansta ctrl_mex 16–170 ms).
- **Amaç ve kısıtın ortak hesapları:** fmincon aynı x için önce amacı, sonra kısıtı çağırır. Üretilen C, her fonksiyonun ağır ara sonuçlarını x'in bit düzeyindeki değerine göre önbelleğe alır, böylece ortak hesap bir kez yapılır. Ortak olmayan durumda önbelleğin maliyeti ihmal edilebilir. `persistent` kullanılmadığı için önbellek tamamen dönüştürücünün denetiminde kalır ve parfor güvenliğini bozmaz (her iş parçacığının kendi bağlamı olur).

## Adım 3: C çalışma kütüphanesi (mrt) — durum

Denetim: `python3 tests/py/ref_temel_check.py` (Linux, `build/libmrt.so`), bölüm seçmek için `--only indirge sirala`.

| Parti | Kapsam | Sonuç |
|---|---|---|
| 1 | oluşturma, eleman eleman matematik, işleçler | tamam |
| 2 | dizinleme, birleştirme, biçim fonksiyonları | tamam |
| 3 | indirgemeler (sum … maxk), sıralama ve küme fonksiyonları | indirge 1209/1212, sirala 264/264 |
| 4 | doğrusal cebir (LAPACK) | lineer 882/890 |
| 5 | polinom/interp, struct/hücre, metin | polinom 136/136, tur 96/96 (+3 anonim fonksiyon), metin 120/120 |
| — | rastgele sayılar (rng, rand, randn, randi, randperm, RandStream) | `tests/py/ref_rasgele_check.py`: ref_rasgele 933 + ref_rasgele2 1094 bit-bit aynı, 0 FAIL; 15 randn ≤4 ulp (philox/threefry Inversion, v4 polar: MATLAB'ın log'u). Hazır üreteçler: twister, simdTwister, combRecursive (tohum ≤ 2^32−3; 2^32−2 ve 2^32−1 doğrusal kurala uymuyor, açık hata veriyor), philox, threefry, v4 (mcg16807), v5normal (shr3cong, randn dahil: 64 katmanlı Ziggurat, kullanıcının paylaştığı `matlab/code_generation/twist.c` ile doğrulandı), v5uniform (swb2712; Moler'in NCM `randtx.m` algoritması, borç sabiti MATLAB'daki gibi 1.11022302462516e-16; randn combRecursive ile aynı double Ziggurat), multFibonacci (mlfg6331_64; SPRNG'nin 63/31 gecikmeli çarpımsal Fibonacci'si, tohumlama veriden çözüldü: 2^61−1 modlu LCG üsleri, ±3^E; State MATLAB'da 130×1 uint64, mrt'de kayıpsız 130×2 [üst alt] double). randperm(n,k) iki yolu da (4k ≥ n: sıralı örnek + inside-out yerleştirme) MATLAB ile aynı. Bekleyen: combRecursive en üst iki tohum, RandStream nesneleri, eski `rand('seed',…)` biçimleri |

Bilinen farklar (MATLAB'ın davranışı modellenemedi; ileride küçük bir yoklama ile çözülecek):

- `prod(x,'omitnan')` ve `cumtrapz(x)`: x'te hem NaN hem Inf bulunan karmaşık uç durum (3 vaka).
- Doğrusal cebirde 8 vaka, hepsi rank eksik ya da tekil girdide yuvarlama gürültüsü (MKL ile OpenBLAS farkı): `cond` (Sg, RD), tekrarlı sütunlu RD'de `svd` sıfır uzayı tabanı ve `qr` yansıtıcısı (6 vaka). Bunlar MATLAB tarafında MKL ile ayrıca denetlenecek (N4).

Ölçülen kurallardan bazıları:

- Toplam ve çarpım ilk elemandan sırayla birikir; 1000 elemanlık vektörlerde bit bit aynı.
- Karmaşık sıralama: önce büyüklük, sonra açı. Artan sıralamada sanal kısmı -0 olan sayı +0 sayılır (-1-0i ile -1+0i eşit); azalan sıralamada açı olduğu gibi alınır. İki sonsuz büyüklükte reel kısım belirler.
- `sort`, `sortrows`, `unique` kararlıdır; NaN artan sıralamada sonda, azalanda başta. Küme fonksiyonlarında her NaN ayrı değerdir.
- `mode` NaN'ları ayrı değer sayar; sanal kısımları sıfır olan karmaşık girdiyi reel işler. `median(x,'all')` da öyle; boyutlu `median` karmaşık sırayı kullanır.
- `maxk`/`mink` NaN'ı her iki yönde sona koyar; `any` NaN parçası olan elemanı yok sayar.

Doğrusal cebir (4. parti) için ölçülen kurallar:

- Linux denetiminde OpenBLAS `Sandybridge` çekirdekleriyle çalışılır (betik kendisi ayarlar). FMA kullanan çekirdekler tekil matrislerde pivotu tam sıfır yapıyor; MATLAB'ın (MKL) küçük pivotu ve RCOND değerleri bu çekirdekte aynen çıkıyor.
- `mldivide`: önce alt, sonra üst üçgen kontrolü (trsm + trcon); gerçek pozitif köşegenli Hermitsel matriste Cholesky, olmazsa LDL'; diğerlerinde LU. Dikdörtgen matriste sütun pivotlu QR, rank toleransı `max(m,n)*eps*|R11|`. Uyarı metinleri ve RCOND değerleri MATLAB'la aynı.
- `mrdivide`: A'nın kendi çarpanlarıyla devrik çözüm ('I' normuyla RCOND).
- `svd` gesdd ile; `eig` Hermitsel matriste syev/heev, diğerlerinde geev (`'nobalance'` için geevx). `eig(A,B)`: A Hermitsel, B pozitif tanımlıysa sygv (V'BV = I), değilse ggev.
- `schur`: Hermitsel girdide özdeğer ayrışımı (T köşegen, artan); diğerlerinde dengelemesiz Hessenberg + QR (gehrd, orghr, hseqr). `'complex'` gerçek Schur biçiminden Givens dönüşümleriyle elde edilir.
- `hess`: Hermitsel girdide sytrd/hetrd (üçlü köşegen), diğerlerinde gehrd.
- `expm`: Al-Mohy & Higham (2009) ölçekleme-kare alma, üçgen girdide köşegen ve üst köşegen kesin değerle; `sqrtm`/`logm`: Schur yöntemi.
- Özvektörler (ve karmaşık Schur vektörleri) sütun başına bir işaret ya da faz çarpanı kadar belirsizdir; bu çarpan MKL'de ve OpenBLAS'ta, hatta OpenBLAS çekirdekleri arasında farklı çıkıyor. Denetim bu çarpanı tanır ve ayrıca sayar; geri kalan her şey (değerler, normalleştirme, sıra) MATLAB'la aynı olmalı.


Polinom, interpolasyon, struct/hücre ve metin (5. parti) için ölçülen kurallar:

- `polyfit`: Vandermonde matrisi, ekonomik QR, `p = R\(Q'*y)`; uyarılar (`PolyNotUnique`, `RepeatedPointsOrRescale`) ve `S`, `mu` çıktıları MATLAB'la aynı. `roots`: baştaki ve sondaki sıfırlar atılır, eşlik matrisinin özdeğerleri.
- `unwrap`: yalnız sonlu elemanlar kullanılır; atlama sayısı `round(dp/2π)` birikir, eşik `max(tol, π)`.
- `spline`: not-a-knot (n+2 değerle uçları sabitlenmiş) kübik; eğimler MATLAB'ın üçlü köşegen sistemini devrik çözerek bulunur (gttrf/gttrs), katsayılar `pwch` biçiminde. `pchip`: Fritsch–Carlson eğimleri. `makima`: değiştirilmiş Akima ağırlıkları.
- `interp1 'linear'`: `(1-t)*v(k) + t*v(k+1)`. `'nearest'` eşitlikte üst noktayı seçer. `'next'`/`'previous'` dış değer: bir yanda uç değeri, öbür yanda NaN. `'cubic'` = `'pchip'` + MATLAB uyarısı.
- `interp1 'spline'`/`'makima'` MATLAB'da griddedInterpolant üzerinden ~1e-14 farklı yuvarlanıyor; denetimde toleransla karşılaştırılır.
- `struct`: hücre değerleri dizi boyutunu belirler (1x1 hücre içeriği her elemana gider); `cell2mat` son hücre boyutundan başlayarak birleştirir; `orderfields` kod birimi sırasıyla; `cellfun`'ın eski metin adları (`'isempty'`, `'length'`, …) ayrıca işlenir; boş girdide çıktı double.
- `sprintf`/`num2str`/`mat2str`: sayılar ikili değerin tam ondalık açılımından biçimlenir (C kütüphanesinin printf'ine bağlı değil; Windows ve Linux aynı sonucu verir). Kurallar: Inf/NaN yazımı; tam sayı olmayan değere `%d` verilirse `%e`; `%s` ile sayı → o kodlu karakter; biçim veri bitene kadar yinelenir, verisi kalmayan ilk dönüşümde çıktı durur; `-0` `%d` ile `0`, `%g` ile `-0`.
- `num2str`: tam sayılarda sütun genişliği basamak sayısı+2 (NaN/Inf varsa en az 5); kesirlilerde hassasiyet `max(⌊log10 max|x|⌋+5, 5)`, genişlik hassasiyet+6 (negatif varsa +1); karmaşıkta reel ve sanal kısım ayrı genişlikte; ortak baştaki ve sondaki boş sütunlar silinir.
- `strcat`: karakter girdilerinde her satırın sondaki boşlukları atılır; hücre girdisi varsa boşluklar korunur. `strrep` örtüşen eşleşmelerin hepsini değiştirir (`strrep('aaa','aa','b')` = `'bb'`). `strsplit` ardışık ayraçları varsayılan olarak birleştirir.
- `regexp`/`regexprep`: kendi düzenli ifade motorumuz (MATLAB sözdizimi: `.` yeni satırı da eşler, `\b` geri silme, `\<` `\>` sözcük sınırı, adlı gruplar, ileri/geri bakış, atomik ve sahiplenici niceleyiciler). Boş eşleşmeler varsayılan olarak atlanır (`'emptymatch'` ile dahil); boş eşleşen bir döngü yinelemesi döngüyü bitirir (Perl kuralı). Python `re` ile 5175 rastgele desende karşılaştırıldı; 1 fark kaldı (iç içe sahiplenici sayılı döngü).

`ip_ref_run('temel2')` yoklamasında (ip_ref_cases_temel2.m) MATLAB'a sorulanlar: `conv` çıktı yönü (uzun satır × kısa sütun), `cplxpair` aynı reel kısımlı çiftlerin sırası, `polyder(a,b)` toplama sırası, `sprintf('%.2f',0.125)` gibi tam ortadaki yuvarlama (MATLAB'ın Windows'ta çifte mi yuvarladığı), `num2str` karmaşık tam sayı ve yalnız pozitif kesirli dizilerde genişlik, `mat2str(-0)`, `regexp` 'once' ile eşleşme yokken boyutlar, `strcmp('', zeros(1,0))`, bazı hata kimlikleri (`struct`, `cell2struct`, `cellfun` tür uyuşmazlığı).

## Adım 4: dönüştürücü (ipc_c) — durum

`matlab/faz1/ipc_c.m`, fonksiyon dosyalarını tek bir C kaynağına çevirir; üretilen C, mrt kütüphanesinin üzerinde çalışır (`mrt/src/mrt_gen.h`).

```matlab
addpath matlab/faz1
R = ipc_c({'dosya1.m', 'dosya2.m'}, 'Out', 'uretilen.c');
```

- **Fonksiyonlar:** her dosyanın ana fonksiyonu `ipc_<ad>` adıyla dışa açılır. Yerel fonksiyonlar dosyaya özeldir. Dosyalar arası çağrılar doğrudan C çağrısıdır. `feval('ad')` ve `str2func('ad')` aynı modüldeki fonksiyonları adla bulur.
- **Dil:**
  - indisleme ve `end` (iç içe dahil), silme, büyüme;
  - `if`/`switch`/`while`/`for` (sütunlar üzerinde), `break`/`continue`;
  - `try`/`catch`, `error`/`warning`/`lastwarn`/`MException`/`rethrow`/`assert`;
  - hücreler ve yapılar; virgüllü listeler (`c{:}`, `s.f`, `[c{1:2}] = deal(...)`, `[s.a] = deal(0)`);
  - anonim fonksiyonlar (değerleri yakalanır, `varargin`, çoklu çıktı);
  - özyineleme, `varargin`/`varargout`, `nargin`/`nargout`/`narginchk`/`nargoutchk`, `exist('x','var')`.
- **Sabitler:** sayısal sabitler, MATLAB'ın okuduğu ikili değerle birebir yazılır (`num2hex`).
- **Desteklenmeyenler** (dönüştürme sırasında satır numarasıyla hata verir): betik dosyaları, iç içe fonksiyonlar, `global`/`persistent`, `"..."` metinleri, tam sayı sabitleri (`0x..`, `..u8`), `eval` ve benzerleri.
- **Kütüphanede olmayan bir fonksiyon** dönüştürmeyi durdurmaz: bir uyarıyla listelenir (`R.missing`). Çağrı çalıştığında adla aranır; bulunamazsa MATLAB gibi `MATLAB:UndefinedFunction` hatası verir.
- **`matlab/faz1/kutuphane` MATLAB yoluna eklenmez.** `ipc_c` bu klasördeki `.m` dosyalarını dosya yoluyla okur. Klasör yolda ya da geçerli klasör olursa dosyaları (`acot`, `filter2`, `gradient`, `del2`, `convn`, ...) MATLAB'ın kendi fonksiyonlarının yerine geçer. C'de yazılmış fonksiyonların yedek `.m` dosyaları `ipcl_` önekiyle durur (`ipcl_ode45.m`, `ipcl_ode23.m`, `ipcl_fminsearch.m`, `ipcl_fzero.m`, `ipcl_fminbnd.m`, `ipcl_interpn.m`, `ipcl_filter.m`, `ipcl_conv2.m`, `ipcl_quadgk.m`, `ipcl_matchpairs.m`, `ipcl_optimset.m`, `ipcl_odeset.m`); bunlar MATLAB fonksiyonlarını gölgelemez. Bu durumda MATLAB süreleri, MATLAB referans değerleri ve Coder derlemeleri bu dosyalardan gelir. MEX tarafı etkilenmez. Deneme ve referans betikleri (`ipc_mex_test`, `ipc_ctrl_test`, `ip_hiz_dogruluk`, `ip_karsilastir`, `ip_ref_run`, `km_uret`, `kg_uret`, `kg_mex_test`) önce `ipc_kutuphane_disari`'yı çağırır. Bu fonksiyon klasörü yoldan uyarıyla çıkarır; klasör geçerli klasörse hata verir.
- **Bellek:** her deyimin ara değerleri deyim sonunda bırakılır. ASan/UBSan altında üretilen kodda ve kütüphanede bellek hatası ya da sızıntı yok.
- **Skaler tip çıkarımı (`'Tip'`, varsayılan `'on'`):**
  - Değeri her noktada gerçel double (ya da logical) skaler olduğu kanıtlanan değişkenler kutusuz C değişkeninde tutulur (`double d_x`, `int b_x`). Bunlarla yapılan işlemler doğrudan C'de hesaplanır: aritmetik, karşılaştırma, `&&`/`||`, `abs`/`floor`/`mod`/`max`/…, `x(k)`/`x(i,j)` okuma ve yazma, `numel`/`size(x,k)`/`isempty`, `for k = a:b`.
  - Döngülerde tipler sabit noktaya kadar yinelenerek bulunur. Dallar birleşince gerekirse değer kutuya alınır.
  - Girdiler için iki gövde üretilir: girdilerin gerçel double (skaler) olduğu varsayılan tipli gövde, bir de genel gövde. Çağrıda girdinin sınıfına bakılıp biri seçilir. Böylece int, single, karmaşık ya da model girdisi yine MATLAB'daki gibi çalışır.
  - Hızlı yolların her biri sınır dışı indis, NaN → logical gibi durumlarda genel yola düşer. Hata kimlikleri ve iletileri aynıdır.
  - `'Tip', 'off'` eski (tamamen kutulu) kodu üretir. Deneme takımlarında iki kip aynı sonucu veriyor (kg 1652 alan, km 1204 alan; ASan temiz).
  - Döngü ağırlıklı kodda hız artışı ölçüldü: kg_dongu 2.6x, km_ara2 4x, km_aritmetik 1.5x. Dizi işlemleri ağırlıklı kodda kazanç azdır (%0–20); ode45/ode23/fminsearch bu yüzden C'ye taşındı (aşağıda).
- **Eleman eleman ifadelerin birleştirilmesi:**
  - `+`, `-`, `.*`, `./`, skalerle `*` ve `/`, tekli eksi ve gerçel sonuçlu `.^`/`^` (tamsayı üs ya da negatif olmayan taban) tek bir C döngüsünde hesaplanır. Örnek: `y + h .* (b21 .* f1 + b22 .* f2)` artık bir değer üretir (önce yedi).
  - İşlenenler önce MATLAB sırasıyla hesaplanır. Çalışma anında hepsi gerçel double ve aynı boyutta (ya da tek elemanlı) ise döngü çalışır. Değilse aynı işlenenlerle yerleşik fonksiyonlar çağrılır (örtük genişleme, başka sınıflar, modeller, hata iletileri).
  - `*`, `/`, `^` işlenenlerinden skaler olması gerekenler çalışma anında denetlenir. Her eleman yerleşik fonksiyonlarla aynı biçimde yuvarlanır, sonuçlar bit düzeyinde aynıdır.
  - Tipsiz (genel) gövdelerde de çalışır.
- **Anonim fonksiyonlar:** Tek ifadeli gövdeler için tipli sürüm üretilir. Tipli koddan yakalanan double skalerler kutusuz kalır. Gövdede dizi/skaler kullanılan parametreler çağrıda denetlenir; uymazsa genel sürüm çalışır.
- **Diğer hızlı yollar:**
  - Skalerlerden kurulan matrisler (`[y(2); ifade]`) doğrudan kurulur.
  - `[x]` tek eleman için birleştirme çağrısı yapılmaz.
  - `a(k)`, `a(i,j)`, `a(:,j)`, `a(i,:)` okuma ve yazma gerçel double dizilerde doğrudan yapılır.
  - `:` her kullanımda yeniden oluşturulmaz.
  - Eşit boyutlu (ya da skaler) gerçel double işlemler genel yineleyici kullanmaz.
  - Küçük 2-B değerler havuzdan başlık sıfırlanmadan alınır.
  - Sayı ve metin sabitleri (tipli kodda sabit skaler ifadeler de) dosya düzeyinde statik değerlerdir (`refs < 0`, hiç serbest bırakılmaz). Döngüde sabit kullanmak bellek ayırmaz; sabite yazılırsa önce kopyalanır.
  - Üretilen kodda referans sayma (`mrt_g_ref`, `mrt_g_rel`, `mrt_g_tfree`) satır içidir. Yalnız son referans `mrt_free` çağırır.
  - `x = <eleman eleman ifade>`: x'in değerini başka bir şey tutmuyorsa ve boyutu sonucunkiyle aynıysa sonuç x'in belleğine yazılır.
  - `x(end + 1) = v`, `x(:, end + 1) = ...` ve `x = [x, a, ...]`: elemanların doğrusal yeri değişmiyorsa (vektör uzaması, sütun ekleme) x yerinde büyür. Blok dolunca yarısı kadar büyütülür, bu yüzden döngüde büyüyen dizi her elemanı O(1) kez kopyalar (önceden her adımda tüm dizi kopyalanıyordu).
  - Ölçülen etki (Linux, 3 vaka toplamı, tipli): km_ode 17.9 → 3.0 ms, km_aritmetik 0.67 → 0.18 ms, km_optim 6.3 → 2.8 ms, kg_matris 1.23 → 0.25 ms (yapıya alan eklemek artık yerinde).
- **Denetimli tip varsayımı (deopt):**
  - Tipi derlemede bilinmeyen bir değer atanınca (dönüştürülen bir fonksiyonun ya da `feval` sonucu, alan, işleç), değişkenin fonksiyondaki kullanımından tipi tahmin edilir: koşulda karşılaştırılan ya da aralıkta kullanılan değişken skaler, indislenen/ölçülen/eleman eleman kullanılan değişken gerçel double dizi. Hücre, yapı, metin ya da mantıksal değer atanan değişken için tahmin yapılmaz.
  - Atamadan hemen sonra değer çalışma anında denetlenir. Tutarsa değişken tipli kalır (skaler ise C double'da). Tutmazsa tipli sürüm değişkenlerini kutulayıp genel sürümü (`g_` gövdesi) aynı deyimin hemen arkasından devam ettirir; çevreleyen `for` döngülerinin aralığı, sırası ve sayısı da aktarılır. Her deyim yine bir kez ve MATLAB sırasıyla çalışır; yalnızca o noktadan sonrası tipsiz koddur.
  - Örnek: `odeget`/`optimget` sonuçları (`rtol`, `hmax`, `tolf`, `maxfun`), `feval` ile alınan türevler ve amaç değerleri artık tipli; ode45 ve fminsearch'te adım ve karşılaştırma işlemleri C double ile yapılır.
  - Yerleşik fonksiyon tip kuralları genişletildi: `norm`, `det`, `trace`, `rank`, `cond`, `nnz` → skaler; `max`/`min` (tek girdi ya da dizi/skaler karışımı), `sort`, `find`, `repmat`, `reshape`, `linspace`, `diff`, `mean`, `inv`, `interp1`, `polyval`, `kron`, … → gerçel double dizi; `[v, i] = sort/max/min(...)`, `[i, j] = find(...)`, `lu`/`qr`/`svd` çıktıları da. `eps(x)` C'de hesaplanır.
  - Deneme: kg'de dize fonksiyonlarında 85 deopt oluştu (beklenen; dize dizileri dizi diye tahmin ediliyor), sonuçlar aynı. Ayrı bir deneme (her konumda: üst düzey, while, iç içe for, if, switch, çoklu çıktı, girdisi tipli fonksiyon) Octave ile 40/40 aynı, ASan'da sızıntı yok.
  - Ölçülen etki (Linux, 3 vaka): km_ode 2.96 → 2.21 ms, km_optim 2.8 → 2.1 ms, km_ara2 1.10 → 0.79 ms.
- **Dizi işlemleri (tipli kod):**
  - Eleman eleman yerleşik fonksiyonlar da birleşik döngüye girer: `abs`, `floor`, `ceil`, `fix`, `round`, `sign`, `exp`, `sin`, `cos`, `tan`, `atan`, `sinh`, `cosh`, `tanh`, `asinh` ve iki girdili `max`, `min`, `mod`, `rem`, `atan2`, `hypot`. Örnek: `abs(fv(1) - fv(2:n+1))` ara dizi üretmeden tek döngüde hesaplanır. Her eleman mrt'nin aynı C fonksiyonuyla yuvarlanır; girdiler gerçel double değilse ya da boyutlar genişleme isterse yerleşik fonksiyonlar çağrılır.
  - Dilimler: `x(a:b)`, `x(:)`, `x(:, j)`, `x(:, a:b)`, `x(a:b, j)`, `x(i, :)`, `x(:, end)` gibi okumalar, sınırlar C double olarak hesaplanınca aralık değeri kurulmadan doğrudan kopyalanır (`mrt_g_slice`). Değerin tamamı aynı biçimde seçiliyorsa kopya da yapılmaz. Sınır dışı, tam sayı olmayan, boş aralık, karmaşık, hücre, yapı, nesne ya da fonksiyon tutamacı genel indislemeye gider (aynı hata iletileriyle).
  - Dilim atamaları: `x(a:b) = v`, `x(:, j) = v`, `x(a:b, j) = v` …, `x` paylaşılmayan gerçel double matris ve `v` skaler ya da seçimin boyunda gerçel double ise yerinde yazılır (`mrt_g_slice_set`). Büyüme, silme, sınıf dönüşümü ve boyut hataları genel atamaya gider.
  - Tip tahmini: `eig`, `roots`, `fft`, `polyeig`, `complex` gibi çoğu zaman karmaşık değer veren fonksiyonların değerini (ya da böyle bir değişkenden türeyen değeri) alan değişken için tahmin yapılmaz. km takımında deopt kalmadı (`rsf2csf`, `polyeig` örnekleri).
  - Yeni dönüştürücü denemeleri: `tests/m/conv/cv_dilim.m` (dilim okuma/atama) ve `cv_ewfn.m` (birleşik fonksiyonlar), `ip_ref_donustur_list`'e eklendi (MATLAB'da `ipc_mex_test`).
  - Deneme: yeni ve önceki dönüştürücünün C çıktıları, her sınıf (double, single, int16, logical, char, karmaşık, hücre, yapı, fonksiyon tutamacı) ve hata durumu için bit bit aynı (dilim 179, dilim atama 202, fonksiyon birleşimi 147 öğe); km takımının tüm satırları önceki dönüştürücüyle aynı; ASan temiz.
  - İndis dizisiyle okuma: `x(J)`, `x(:, J)`, `x(J, :)` (J gerçel double tam sayılar) ara bellek ayırmadan toplanır. Küçük gerçel vektörlerin `sort`'u (64 elemana kadar) doğrudan sıralanır (NaN sırası ve kararlılık MATLAB'daki gibi).
  - Paylaşılan diziye atama: `p0 = p; p0(k) = v` ve `q = A; q(:, j) = v` gibi atamalarda dizi bir kez kopyalanıp yerinde yazılır (genel atama yolu yerine).
  - Aralık döngüleri: `for k = a:s:b` (sınırlar C double) aralık dizisi kurulmadan döner; adet MATLAB'ın colon kuralıyla (tolerans, NaN/Inf) hesaplanır. Döngü değişkeni ise `a:s:b` değerinin elemanları değil, `a + k*s`'dir (k = 0, 1, ...): R2019b MEX raporunda `for v = 0:0.1:1` döngüsünün 7. değeri 0.6000000000000001 çıktı, `0:0.1:1` dizisinin 7. elemanı (iki uçtan hesap) ise 0.6. Genel kodda da aynı kural uygulanır (`mrt_g_for_range`); dizi yalnızca döngü genel koda devredilirse kurulur.
  - Skaler sürümler: tipli koddan bir yerel fonksiyon gerçel double skaler (ve gerçel double dizi) argümanlarla çağrılıp ilk çıktısı her dönüş noktasında gerçel double skaler çıkıyorsa, fonksiyonun ayrı bir C sürümü üretilir: skalerler C double olarak geçer, sonuç C double döner (kutulama, girdi denetimi ve `nargchk` yok). Eksik girdiler (`nargin` ile varsayılan) desteklenir; özyinelemeli çağrılar ve dizi döndüren yollar normal çağrıyla kalır. Bu sürümlerde tip tahmini yapılmaz, dolayısıyla genel koda devir de yoktur; hatalar aynı kimlik ve iletiyle çıkar.
  - Kütüphane: `interpn` (ve onu kullanan `interp2`/`interp3`) kübik ve 2-B/3-B lineer yollarında küçük dizi ve özyineleme olmadan yazıldı; işlem sırası aynı kaldığı için sonuçlar eskisiyle bit bit aynı (Octave'da 540 vaka).
  - Yeni dönüştürücü denemeleri: `cv_skaler.m` (skaler sürümler) ve `cv_aralik.m` (aralık döngüleri, döngü içinde devir, paylaşılan diziye atama).
  - Ölçülen etki (Linux, 3 vaka, tipli): km_optim 2.11 → 1.34 ms, km_ode 2.21 → 1.88 ms, km_ara2 0.79 → 0.50 ms, km_fourier 0.32 → 0.29 ms, km_integral 0.24 → 0.23 ms.
  - Orta boy değer havuzu: 512 bayta kadar veri tutan değerler (8x8 matris, 64 elemanlı vektör) de iş parçacığına özel bir havuzdan alınır; döngüde her adımda yığın (heap) çağrısı yapılmaz.
  - `x(:)` bir sütun vektöründe aynı değeri döndürür (kopya yok). Tek girdili `max`/`min`/`sum`/`prod`, gerçel double vektörde genel indirgeme yolunu kullanmaz; işlem sırası, NaN kuralı ve eşit değerlerde ilk indis aynıdır.
  - Anonim fonksiyon çağrısında yakalanan değerler ve argümanlar (16'ya kadar) yığında toplanır, her çağrıda bellek ayrılmaz.
  - Anonim fonksiyonun ikinci tipli sürümü: yakalanan değerlerden gövdede gerçel double kullanılanlar (örnek: `@(t,y) [y(2); -w^2*y(1)]` içindeki `w`) tutamaç oluşturulurken gerçel double skaler ise, gövdesi bu değerleri C double alan sürüm seçilir. Seçim tutamaç oluşturulurken bir kez yapılır (yakalanan değerler sonra değişmez).
  - Ölçülen etki (Linux, 3 vaka, tipli): km_ode 1.82 → 1.67 ms (değer sayısı 36110 → 32663), km_optim 1.27 → 1.14 ms, km_integral 0.21 → 0.20 ms. Sonuçlar km/kg takımlarında, ref_temel, ref_obj, rasgele ve dönüştürücü listesinde (103 vaka, MATLAB verisi) aynı; ASan temiz.
  - Birleşik ifadede matris çarpımı: tipli kodda iki düz işlenenin (değişken ya da indeks) ikisi de gerçel double dizi tipliyse (`f * E`, `f * hB(:, 1)`) çarpım ayrı bir işlenen olarak `mtimes` ile hesaplanır, ifadenin geri kalanı tek döngüde kalır. Önceden çarpımın bir yanının skaler olması gerektiği için döngü her seferinde genel yola düşüyordu (ode23'te `y + f * hB(:, 1)` ve `(f * E) ./ max(...)`). Bileşik işlenenler (`(a - b) * (c - d)`, `2 * m * s`) ve tipi bilinmeyen işlenenler eskisi gibi döngüde kalır (çalışma anında skaler denetimi).
  - Çalışma anı: gerçel double matrislerin `*`'ı aynı dgemm çağrısını değerlerin kendi verisi üzerinde yapar (ara kopya yok). Vektör `norm`'u veriyi yerinde okur. Gerçel skaler `^` ve `.^` sonuç gerçelse genel yolu kullanmaz (negatif taban ve tam sayı olmayan üs genel yola gider).
  - Yeni deneme: `cv_ewmat.m` (birleşik ifadede matris çarpımı/bölümü, çalışma anında skaler olan dizi, iç boyut hatası, boş çarpım, karmaşık/mantıksal/char işlenen, vektör norm'ları, skaler üslerin gerçel/karmaşık sonuçları); yeni ve önceki çalışma anı ile bit bit aynı.
  - Ölçülen etki (Linux, 3 vaka, tipli): km_ode 1.67 → 1.39 ms (değer sayısı 32663 → 31583); diğer km testlerinde değer sayısı değişmedi (±3).
  - Birleşik ifadede dilim görünümü: döngüye giren bir dilim (`x(a:b)`, `f(:, k)`, `f(:, a:b)`, `f(a:b, k)`) gerçel double bir matrisin bellekte tek parça duran birden çok elemanıysa kopyalanmaz; döngü veriyi yerinde okur (`mrt_g_slice_view`, yığında başlık). Döngü genel yola düşerse (karmaşık/tam sayı/single işlenen, boyut uyuşmazlığı) dilim önce kopyalanır (`mrt_g_unview`). Tek parça olmayan dilimler (`f(1:2, 1:2)`, bir satır), tek eleman, `x`'in tamamı, boş ve sınır dışı dilimler eskisi gibi kopyalanır; hatalar aynı. Sonuç `x`'in kendisine yazılırken görünüm `x` ile aynı boyutta olamadığından (tamamı hariç) yerinde yazma ile çakışmaz.
  - Yeni deneme: `cv_gorunum.m` (görünümlü ve kopyalanan dilimler, döngüde aynı değişkene yazma, boş dilim, başka sınıflar, sınır dışı indis); dönüştürücünün önceki sürümüyle bit bit aynı, ASan temiz.
  - Ölçülen etki: km_ode değer sayısı 31583 → 27695 ve komut sayısı (callgrind) %5 az (ode45 ara değer hesabı `ntrp45` %33 az), km_optim değer sayısı 23389 → 20661. Sonuçlar km/kg, ref_temel, ref_obj, rasgele ve dönüştürücü listesinde aynı.
  - `optimget` ve `odeget` çalışma anında C ile yazıldı (kütüphanedeki `.m` sürümleri kaldırıldı): her çağrıda `fieldnames` ve `strcmpi` döngüsü yok. Kural aynı: alan adı büyük/küçük harf ayrımı olmadan eşleşir, boş ya da olmayan değer varsayılanı verir. MATLAB'daki gibi boş seçenek (`[]`, `{}`, 0x0 yapı dizisi) varsayılanı verir (eski kütüphane sürümü boş yapı dizisinde hata veriyordu); çok elemanlı yapı dizisinde MATLAB'daki gibi (`deger = o.(ad)`) ilk elemanın alanı okunur (MATLAB verisi: `cv_secenek` 16. çıktı).
  - Yeni deneme: `cv_secenek.m` (adın yazımı, boş/eksik değer, varsayılan, yapı dizileri, boş seçenek, döngüde değişken ad). Octave'ın kendi `odeget`'i büyük/küçük harf ayırdığından Octave referansı eski kütüphane sürümüyle üretildi.
  - Ölçülen etki: km_ode değer sayısı 27695 → 25793, süre ~1.39 → 1.28 ms; km_optim 20661 → 19809 değer.
  - Düzeltme (tamsayı ve single argümanlar): sayısal sınıf tablosunda olmayan yerleşik fonksiyonlar tamsayı argümanda hata veriyor, single argümanı double'a çevirip sonucu single'a çeviriyordu. Değerleri olduğu gibi taşıyan fonksiyonlar (`feval`, `cellfun`, `arrayfun`, `structfun`, `deal`, `struct`, `setfield`, `getfield`, `isfield`, `fieldnames`, `rmfield`, `orderfields`, `struct2cell`, `cell2struct`, `cell2mat`, `iscellstr`, `ischar`, `isstring`, `isobject`, `func2str`), boyut argümanı alanlar (`ones`, `eye`, `nan`, `inf`, `true`, `false`, `cell`, `rand`, `randn`) ve `find` artık doğrudan çağrılıyor; `error`, `warning`, `MException`, `assert`, `strcmp` ailesi, `isletter`, `isspace` tamsayıları double olarak alıyor (`sprintf` gibi). Örnek: `feval(f, int32(5))`, `struct('a', int8(3))`, `ones(int32(2), 1)` hata vermiyor; `ones(single(2), 1)` ve `find(single(...))` double döndürüyor. `arrayfun`/`cellfun` tek tip çıktıda tamsayı ve single sonuç kabul ediyor.
  - Yeni deneme: `cv_sinif.m` (60 öğe; Octave ile aynı).
  - Denetimli gerçel işlemler (Coder'daki gibi): tipli kodda `x = ...` atamasının sağ tarafındaki skaler `sqrt`, `log`, `log2`, `log10`, `log1p`, `asin`, `acos`, `acosh`, `atanh` ve genel `^` (negatif olabilecek taban, tam sayı olmayan üs) gerçel sonuç varsayılarak C double ile hesaplanır. Sonuç karmaşık çıkacaksa (negatif sayının karekökü, `acos(2)`, `(-8)^(1/3)`) deyim çalıştırılmadan önce genel koda devredilir ve deyim orada baştan, karmaşık sonuçla çalışır. Bunun için deyim yeniden çalıştırılabilir olmalı: sağ taraf ve sol taraftaki indisler yalnız değişken, sabit, işleç ve yan etkisiz matematik fonksiyonlarından oluşur, sol taraf bir değişkendir. Gerçel sonuçlar yerleşik fonksiyonlarla aynı C fonksiyonundan geldiği için bit bit aynıdır. Örnek: ode45'teki `temp = 1.25*(err/rtol)^pow` artık genel `mpower` çağırmıyor.
  - Yeni deneme (`gt_guard`: döngüde ve while'da her fonksiyon, gerçel ve karmaşık sonuçlu girdiler): önceki dönüştürücüyle bit bit aynı, Octave ile aynı, ASan temiz. Ölçülen etki (Linux, 3 vaka, tipli): km_ode 1.33 → 1.22 ms (değer sayısı 25793 → 22519), km_optim 1.10 → 1.00 ms (19809 → 17320).
  - `ode45`, `ode23` ve `fminsearch` çalışma anında C ile yazıldı (`mrt_ode.c`, `mrt_optim.c`; Coder'ın ürettiği yapı gibi: türev ve amaç fonksiyonu dışında değer kutusu yok, adımlar C double dizilerde). İşlem sırası kütüphanedeki `.m` dosyasıyla aynı (aynı katsayılar, aynı ifade sırası, `max`/`min`/`eps`/`^` için aynı C çekirdekleri, `ode23`'teki matris çarpımları `mtimes` ile aynı `dgemm` çağrısı), sonuçlar bit bit aynı.
  - Kütüphane dosyaları `ipcl_ode45.m`, `ipcl_ode23.m`, `ipcl_fminsearch.m` adını aldı. Dönüştürücü, çağrılan bir yerleşik fonksiyonun `ipcl_<ad>.m` eşi varsa onu da modüle ekler. C sürümünün almadığı girdilerde bu dosya çalışır:
    - `ode45`/`ode23`: 3 veya 4'ten farklı argüman, 2'den çok çıktı (`sol` yapısı dahil), gerçel double olmayan `tspan`/`y0`, boş `y0`, skaler olmayan `RelTol`/`MaxStep`/`Refine`/`InitialStep`, boyu 1 ya da `numel(y0)` olmayan `AbsTol`, negatif `MaxStep`, tam sayı olmayan ya da çok büyük `Refine`.
    - `fminsearch`: 2 veya 3'ten farklı argüman, 4'ten çok çıktı, gerçel double olmayan ya da boş `x0`, gerçel double skaler olmayan `TolX`/`TolFun`/`MaxFunEvals`/`MaxIter` (`MaxFunEvals`/`MaxIter` metinse `.m`'deki gibi varsayılan kullanılır). Kütüphane sürümü gibi başka seçenekleri (`Display`, `OutputFcn`, ...) okumaz.
    - Türev ya da amaç fonksiyonu gerçel double ve beklenen boyda olmayan bir sonuç verirse (karmaşık, single, yanlış boy) `.m` dosyası baştan çalışır. Rastgele akış önce geri alınır, yani `rand` kullanan türevler aynı sayıları görür. Önceki çağrıların başka yan etkileri (yazdırma, uyarı, global değişken) ikinci kez olur.
  - `x^2` (skaler ve eleman eleman) `x*x` olarak hesaplanır; MATLAB ve Coder da böyle yapar. glibc'de `pow(x, 2)` 2·10⁸ rastgele sayının 170875'inde `x*x`'ten 1 ulp farklı. Dönüştürücü basit işlenenlerde (`x^2`, `y(i)^2`) çarpımı doğrudan yazar.
  - Fonksiyon tutamaçlarında (`@rand`) yerleşik fonksiyon adı çağrı listesine eklenir; rastgele sayı kullanımı tutamaçla da algılanır.
  - Yeni denemeler: `gt_ode` (75 çıktı: çıktı biçimleri, seçenekler, geriye integrasyon, uyarılar, patlayan çözüm, yolda karmaşık sonuç, `rand`'lı türev, yanlış boy, tutamaç ve `feval` ile çağrı) ve `gt_fmins` (128 çıktı: biçimler, seçenekler, sınırlar, NaN/Inf, eşitlikler, karmaşık geçiş, single, yanlış boy). İkisi de önceki dönüştürücüyle bit bit aynı, ASan temiz.
  - Ölçülen etki (Linux, 3 vaka, tipli): km_ode 1.22 → 0.39 ms (değer sayısı 22519 → 5277), km_optim 1.00 → 0.45 ms (17320 → 8399). Coder (Windows): km_ode 0.16 ms, km_optim 0.13 ms. Sonuçlar ref_temel, ref_obj, rasgele, temel2 ve dönüştürücü listesinde aynı; km'de tek fark ode45'in bir öğesinde 4 ulp'lik değişim (MATLAB'a uzaklık aynı, MATLAB'ın kendi ode45 sırası farklı).
  - Aynı yöntemle `fzero`, `fminbnd` (`mrt_optim.c`) ve `interpn` (`mrt_interpn.c`; `interp3` de onu çağırır) C'ye taşındı. Kütüphane dosyaları `ipcl_fzero.m`, `ipcl_fminbnd.m`, `ipcl_interpn.m` oldu. C sürümünün almadığı girdiler:
    - `fzero`: 2 veya 3'ten farklı argüman, 4'ten çok çıktı; gerçel double olmayan, 1 ya da 2 elemanlı olmayan başlangıç; sonlu olmayan aralık; gerçel double skaler olmayan `TolX`/`MaxFunEvals`/`MaxIter`. Bunlarda `.m` (hata iletisi dahil) çalışır. Fonksiyon değeri gerçel double skaler değilse (karmaşık, single, vektör) `.m` baştan çalışır. Fonksiyon çağrısından sonraki hatalar (uç değerler sonlu değil, işaretler aynı, başlangıç değeri sonlu değil) C'de aynı kimlik ve iletiyle verilir.
    - `fminbnd`: 3 veya 4'ten farklı argüman, gerçel double skaler olmayan sınırlar veya seçenekler; fonksiyon değerinde `fzero` ile aynı kural.
    - `interpn`: gerçel double olmayan ızgara, değer, sorgu ya da dışdeğer (`extrapval`), metin dışdeğer, 2'den az ızgara noktası (`'cubic'`te 3), ızgaradan az değer, ilk sorgudan kısa sorgular, 2-B ve 3-B dışında `'cubic'`, ASCII dışı yöntem adı. Bunlarda `.m` çalışır (fonksiyon çağrısı olmadığından yan etki yok).
  - `feval(tutamaç, ...)` (üretilen kodda tutamaç çağrıları ve C'deki `ode45`/`fminsearch`/`fzero`/`fminbnd`) artık doğrudan tutamacı çağırır; argüman sınıfı taraması atlanır (`feval` nesne, single ve tamsayıları zaten olduğu gibi geçirir).
  - Yeni denemeler: `gt_interp` (79 çıktı: yöntemler, dışdeğer, kenarlar, NaN/Inf, sorgu biçimleri, düzensiz/azalan/tekrarlı ızgaralar, 1-B/3-B/4-B, `interp3`, başka sınıflar, hatalar, tutamaçla çağrı) ve `gt_fzbnd` (392 çıktı: aralık ve başlangıç noktası, seçenekler, bayraklar -2/-3/-5/-6/0, uç noktada kök, karmaşık geçiş ve `rand`, başka sınıflar, hatalar). İkisi de önceki dönüştürücüyle bit bit aynı, ASan temiz. Not: `.m` sürümünde `fzero(f, int8(2))` tamsayı bölmede adım 0 kaldığı için bitmez (C sürümü bu girdiyi `.m`'ye bırakır); bu durum denemede yok.
  - Ölçülen etki (Linux, 3 vakanın toplamı, tipli): km_ara2 482 → 83 µs, km_optim 447 → 309 µs, km_ode 389 → 363 µs (feval kısayolu). Sonuçlar km/kg, ref_temel, ref_obj, rasgele, temel2 ve dönüştürücü listesinde aynı.
  - `filter` de C'ye taşındı (`mrt_filter.c`, yedeği `ipcl_filter.m`). Katsayılar önce `a(1)`'e bölünür, sonra aynı doğrudan biçim II (devrik) döngüsü `.m` ile aynı ifade sırasıyla çalışır; `zf` boyutu `.m` ile aynı. C sürümünün almadığı girdiler (bunlarda `.m` çalışır, hata iletisi dahil): 3–5 dışında argüman, 2'den çok çıktı; gerçel double olmayan `b`, `a`, `x` ya da boş olmayan `zi`; boş `a` veya `a(1) == 0`; 1–8 aralığında tamsayı skaler olmayan `dim`; boyu uymayan `zi`. Boş `zi`/`dim` (her sınıf) varsayılan sayılır.
  - Yeni deneme `gt_filter` (103 çıktı: FIR/IIR, `a(1) ≠ 1`, `zi`/`zf` boyutları, `dim` 1–3, satır/sütun/N-B, boş girdiler, NaN/Inf, karmaşık ve başka sınıflar, hatalar): önceki dönüştürücüyle bit bit aynı, ASan temiz. Octave farkları yalnız hata iletisi metninde.
  - Ölçülen etki (Linux, 3 vakanın toplamı, tipli): km_fourier 272 → 168 µs. Sonuçlar km/kg, ref_temel, ref_obj, rasgele, temel2 ve dönüştürücü listesinde aynı.
  - `conv2` de C'ye taşındı (`mrt_conv2.c`, yedeği `ipcl_conv2.m`; `filter2` ve `convn` onu çağırır). `.m` dosyası her (i, j) için `B(i,j)*A`'yı tam sonucun bir bloğuna ekler (j dışta, i içte, sıfırdan başlayarak); C sürümü aynı terimleri aynı sırayla, ama yalnız şeklin (`'full'`, `'same'`, `'valid'`) tuttuğu bölgeye ekler. Ayrılabilir biçim (`conv2(u, v, A)`) `.m`'deki gibi önce sütunlarda `u(:)`, sonra satırlarda `v(:).'` ile. C sürümünün almadığı girdiler (bunlarda `.m` çalışır): gerçel double olmayan (karmaşık, single, tamsayı, mantıksal) ya da 2-B olmayan dizi, boş dizi (ayrılabilir biçimde boş ara sonuç dahil), başka şekil adı, 2–4 dışında argüman, birden çok çıktı.
  - FFT: dönme çarpanları (birimin kökleri) artık her vektör için değil, her uzunluk için bir kez hesaplanıyor ve iş parçacığı başına son dört uzunluk için saklanıyor (4096'ya kadar); değerler aynı. Özyinelemenin son adımı (uzunluk 1) kopya oldu, her zaman etkisiz olan bir mod işlemi kaldırıldı, gerçel double girdi doğrudan okunuyor. Sonuçlar önceki çalışma anıyla bit bit aynı (`gt_fft`: 213 çıktı; uzunluklar 1–128 ve 4096, 4097, 6000; matris, N-B, dolgu/kesme, `fft2`/`fftn`, `'symmetric'`, NaN/Inf; ASan temiz).
  - Yapı alanı ekleme: alan adı araması satır içi karşılaştırmayla, tek elemanlı yapının alan dizileri tek tek değil ikiye katlanarak büyüyor (`mrt_val`'a `fcap` alanı eklendi; üretilen sabit değerler buna göre yazılıyor).
  - Önceden var olan bir hata düzeltildi: `x.f = x` (yeni alan) eski `x`'i bıraktıktan sonra ona başvuruyordu (use-after-free; bellek bozulması ya da yanlış hata). Var olan alanda (`x.y = x`) değer kendini içeren bir döngü oluşturuyordu. Şimdi atanan değer önce tutuluyor; `x` gerektiğinde kopyalanıyor (MATLAB'daki gibi eski `x` saklanır). Yeni denemeler: `gt_sy` (kendine atama: yapı, hücre, yapı dizisi; Octave ile 14/14 aynı) ve `gt_struct` (40 alana kadar büyüme, paylaşılan kopyalar, `rmfield`, `orderfields`, iç içe yapılar, yapı dizileri; önceki çalışma anıyla 55/55 aynı). İkisi de ASan temiz, çalışma anı kaynaklı sızıntı yok.
  - Yeni deneme `gt_conv2` (98 çıktı: üç şekil, çekirdek boyutları, A'dan büyük çekirdek, vektörler, skalerler, ayrılabilir biçim, büyük/küçük harf şekil adı, NaN/±Inf, -0, taşma, karmaşık/single/tamsayı/mantıksal/boş/N-B girdiler, hatalar, `filter2`, `convn`, tutamaçla çağrı): önceki dönüştürücüyle bit bit aynı, ASan temiz.
  - Ölçülen etki (Linux, 3 vakanın toplamı, tipli): km_fourier 168 → 74–78 µs (conv2 → 122, FFT → 87, yapı alanları → ~76). Sonuçlar km/kg, ref_temel, ref_obj, rasgele, temel2 ve dönüştürücü listesinde aynı.
  - `quadgk` de C'ye taşındı (`mrt_quadgk.c`, yedeği `ipcl_quadgk.m`). Aralık dönüşümü (sonlu, yarı sonsuz, iki yanı sonsuz), 15 noktalı Gauss–Kronrod kuralı, alt aralık bölme ve yakınsama testi `.m` ile aynı ifade sırasıyla çalışır. Ağırlıklı toplamlar `.m`'deki gibi matris çarpımıyla (tek dgemm çağrısı) yapılır; düğüm noktaları (`NODES*halfh + mid`) ise doğrudan hesaplanır (BLAS'ın sıfırdan başlayan toplamıyla aynı bitler). Uyarılar (`NonFiniteValue`, `MinStepSize`, `MaxIntervalCountReached`) `.m`'deki sırayla verilir. C sürümünün almadığı girdiler (bunlarda `.m` çalışır, ilk fonksiyon çağrısından önce): gerçel double skaler olmayan ya da NaN sınırlar; `RelTol`, `AbsTol`, `MaxIntervalCount`, `Waypoints` dışında seçenek adı; gerçel double olmayan seçenek değeri (`Waypoints` dışında skaler); tek sayıda seçenek argümanı; sonlu olmayan ya da dönüşümde karmaşık noktaya düşen ara noktalar; 2'den çok çıktı. Fonksiyon değeri argümanıyla aynı boyda gerçel double satır değilse `.m` baştan çalışır (rastgele sayı durumu geri alınır).
  - Rastgele sayı durumu işaretleri: C'deki `ode45`, `ode23`, `fzero`, `fminbnd`, `fminsearch` ve `quadgk`, `.m`'ye dönebilmek için fonksiyon çağrılarından önce rastgele sayı durumunu kopyalıyordu (yaklaşık 7 KB, her çağrıda). Şimdi kopya ancak akış işaretten sonra ilk kez değiştiğinde alınıyor (`mrt_ctx`'e `rng_mark` alanı eklendi; iç içe işaretler zincirle bağlı). Davranış aynı: `.m` baştan çalışırken durum yine geri yükleniyor. Not: başlık dosyası değiştiği için (`fcap`, `rng_mark`) tüm MEX dosyaları yeniden derlenmeli (`ipc_build` kaynaktan derler).
  - Tek girdili fonksiyonlar (`abs`, `exp`, `log`, `sqrt`, `sin`, `cos` ve diğerleri) gerçel double girdide elemanları doğrudan okuyor; `log` ve `sqrt` ilk negatif elemana kadar gerçel döngüde kalıp oradan karmaşığa geçiyor (önceki gibi).
  - Yeni denemeler: `gt_quadgk` (300 çıktı: km_integral vakaları, dört aralık türü ve ters yön, `A == B`, NaN sınırlar; ara noktalar: sırasız, uçta, sütun, boş, NaN/Inf, karmaşık, single; seçenek adlarında büyük/küçük harf, tekrarlı seçenekler, `MaxIntervalCount` 0/12/NaN, bilinmeyen seçenek; uyarılar; karmaşık/single/skaler/sütun/mantıksal fonksiyon değeri; sonradan skalere dönen fonksiyon (`rand` ile); hata veren fonksiyon; başka sınıftan sınırlar; 1 ve 3 çıktı; tutamaçla çağrı), `gt_rngmark` (27 çıktı: iç içe işaretler; fonksiyon içinde ilk `rand`; `quadgk` içinde `ode45`, `ode45` içinde `fzero`; hatalar; fonksiyon içinde `rng(5)`) ve `gt_unary` (47 fonksiyon × 15 girdi = 705 çıktı). Üçü de önceki dönüştürücü ya da çalışma anıyla bit bit aynı, ASan temiz.
  - Ölçülen etki (Linux, 3 vakanın toplamı, tipli): km_integral 161 → ~39 µs (quadgk → 47, düğüm hesabı ve tek girdili fonksiyonlar → 41, rastgele sayı işaretleri → 39). Sonuçlar km/kg, ref_temel, ref_obj, rasgele, temel2 ve dönüştürücü listesinde aynı.
  - `matchpairs` de C'ye taşındı (`mrt_matchpairs.c`, yedeği `ipcl_matchpairs.m`). Aynı (m+n)×(m+n) maliyet matrisi (yasak çiftler için sınır aynı toplamla), aynı en kısa artıran yol (Macar) adımları aynı karşılaştırmalarla; çiftler sütuna göre sıralı, eşleşmeyen satır/sütun listeleri `setdiff` ile aynı biçimde (tek satırlı ya da tek sütunlu maliyette satır vektör). C sürümünün almadığı girdiler (bunlarda `.m` çalışır, hata iletisi dahil): gerçel double 2-B olmayan ya da boş maliyet; sonlu gerçel double skaler olmayan `costUnmatched`; char satır olarak `'min'`/`'max'` olmayan hedef; 2–3 dışında argüman, 3'ten çok çıktı; sonlu olmayan sınır.
  - Yeni deneme `gt_matchpairs` (256 çıktı: km_ek vakaları, kare/dikdörtgen/1×n/n×1 maliyetler, yedi `costUnmatched` değeri, eşitlikler, Inf/NaN/-Inf yasak çiftler, taşan sınır, hedef adlarının büyük/küçük harfi, hatalı hedefler, başka sınıflar, boş ve 3-B maliyet, 1–4 çıktı, 30×20 problem, tutamaçla çağrı): önceki dönüştürücüyle bit bit aynı, ASan temiz. 94 çağrının 30'u `.m`'ye düşüyor (hepsi beklenen girdiler).
  - Ölçülen etki (Linux, 3 vakanın toplamı, tipli): km_ek 924 → 605 µs. km_ek sonuçları MATLAB referanslarına göre aynı (124 alan aynı, 11 alan bilinen birkaç ulp'lik LAPACK farkı).
  - `sum(<eleman eleman ifade>)` tek döngüde: tek argümanlı yerleşik `sum`'ın argümanı birleştirilebilen bir eleman eleman ifade olduğunda (`sum((v - [a, b, 1]) .^ 2)`, `sum(abs(x - c))` gibi), elemanlar ara dizi oluşturulmadan tek döngüde toplanıyor. Toplama sırası çalışma anının `sum`'ıyla aynı (ilk elemandan başlayıp sırayla), sonuç bit bit aynı. Döngü yalnız işlenenler gerçel double ve sonuç en az bir elemanlı 2-B vektör olduğunda çalışır. Öteki durumlarda ifade önceki gibi yerleşiklerle hesaplanıp `sum` çağrılır, hata iletileri dahil: matris, N-B, boş, örtük genişletme, başka sınıflar, `*` `/` `^` için skaler olmayan işlenen. Anonim fonksiyon gövdesi `sum(...)` olduğunda da geçerli. Birden çok çıktı istenirse `sum`'ın hatası (`MATLAB:TooManyOutputs`) ifade hesaplandıktan sonra verilir. `sum` adında bir değişken ya da kullanıcı fonksiyonu varsa uygulanmaz.
  - `x .^ 2` düz ad olmayan işlenenlerde de satır içi hesaplanıyor (`mrt_k_sq`). Sonuç `mrt_k_pow(x, 2)` ile aynı: NaN için NaN, öteki değerlerde `x*x`. Eleman eleman döngü denetiminde (`mrt_g_ew`) boyut karşılaştırması `memcmp` yerine satır içi yapılıyor.
  - Bellek havuzu: 512 B'den büyük değerler (10×10 matris gibi) her seferinde heap'ten alınıyordu. Windows raporunda bunun maliyeti yaklaşık 361 ns, havuzdan bir skalerinki 21 ns. İki yeni boyut sınıfı eklendi: 4 KB'a kadar (22×22 matris, 512 elemanlı vektör) ve 32 KB'a kadar (64×64 matris). İş parçacığı başına en çok 128 ve 16 blok tutuluyor (toplam ~1.7 MB). Değerler değişmedi, yalnız bellek ayırma hızlandı.
  - `optimset` ve `odeset` C'ye taşındı (`mrt_struct.c`, yedekleri `ipcl_optimset.m`, `ipcl_odeset.m`). Alan listesi ve sırası aynı, adlar büyük/küçük harf duyarsız. Yapı argümanlarından yalnız boş olmayan alanlar alınıyor; `optimset` char olmayan boş argümanı atlıyor. Değer eksikse hata aynı (`MATLAB:optimset:NoValueForParam` / `MATLAB:odeset:NoValueForParam`). C sürümünün almadığı girdiler (bunlarda `.m` çalışır): char satır olmayan ya da seçenek adı olmayan ad; 1×1 olmayan yapı; seçenek adı olmayan alanı ya da model nesnesi tutan yapı; model nesnesi argüman; birden çok çıktı.
  - Yeni denemeler:
    - `gt_ewsum` (90 çıktı): satır/sütun vektör, skaler, özel değerler (NaN/±Inf/-0, taşma), toplama sırası, 1000 elemanlı vektör, `abs`/`max`/`mod`/`exp`, hücreden gelen skaler ve dizi işlenenler, matris/boş/N-B/örtük genişletme, single/tamsayı/karmaşık/mantıksal/char, `F(:, k)` gibi dilimler, döngüler, hatalar, `sum` adlı değişken. Anonim fonksiyonlarda: tipli yakalanan skalerler, yakalanan diziler, 2 çıktı, `cellfun`, `feval`, `fminsearch`.
    - `gt_ewsum2`: `sum` adlı yerel fonksiyon.
    - `gt_optset` (46 çıktı): adların harfi, yapılar, boş argümanlar, `.m`'ye düşen girdiler, hatalar, `fminsearch`/`fzero`/`ode45` ile kullanım.
    - Hepsi önceki dönüştürücüyle bit bit aynı, ASan temiz.
  - Ölçülen etki (Linux, 3 vakanın toplamı, tipli): km_optim 302 → 222 µs, km_ode 346 → 291 µs, km_ek 596 → 493 µs. Sonuçlar km/kg, ref_temel, ref_obj, rasgele, temel2 ve dönüştürücü listesinde aynı.

**MEX olarak derleme:** `ipc_build` dosyaları dönüştürür ve her dosya için bir MEX dosyası derler (`amac.m` → `amac_c.mexw64`). MEX dosyası özgün fonksiyonla aynı biçimde çağrılır:

```matlab
addpath matlab/faz1
R = ipc_build({'amac.m', 'kisit.m'});   % amac_c, kisit_c
f = amac_c(x);                           % amac(x) ile aynı
```

- **Değer türleri:** girdiler ve çıktılar MATLAB'daki türleriyle geçer: double (gerçel/karmaşık), logical, char, hücre ve yapı dizileri (her boyutta), adlı fonksiyon tutamaçları ve Control modelleri (`ss`, `tf`, `zpk`, `frd`, `genss`, `uss`, `tunableGain`, `AnalysisPoint`, `ultidyn`, `realp`; hücre ve yapıların içinde de). single ve tam sayı sınıfları (int8…uint64; single karmaşık da olabilir) da aynı sınıfla geçer. Desteklenmeyen bir tür (seyrek, başka nesneler, model dizileri) türün adıyla hata verir; sessizce dönüştürülmez. Model kullanan MEX dosyaları için `matlab/faz1` yolda olmalı (`ipc_obj`).
- **nargout:** olduğu gibi geçer; `varargout` ve `ans` MATLAB'daki gibi davranır.
- **Hatalar, uyarılar ve çıktı:**
  - hatalar aynı kimlik ve iletiyle MATLAB hatası olur;
  - uyarılar MATLAB'ın uyarı durumuna ve `lastwarn`'a gider;
  - `fprintf`/`disp` komut penceresine yazar.
- **Rastgele sayılar:** kod rastgele sayı kullanıyorsa MEX dosyası MATLAB'ın genel akışını (`rng`) çağrıdan önce okur, sonra geri yazar. Böylece `rand`/`randn`/… MATLAB'ın kendi dizisini sürdürür. Octave'da MATLAB biçimli bir `rng` ile denendi: değerler MATLAB'ın twister dizisiyle aynı ve çağrılar arasında süreklilik var. `rng` fonksiyonu R2019b'de çağrı başına birkaç yüz µs sürüyor (hiz_dogruluk raporu: km_rasgele'de okuma + yazma ≈1.2 ms, C kodunun kendisi ≈30 µs). Bu yüzden varsayılan üreteçte (mt19937ar, Ziggurat, Antithetic kapalı, FullPrecision açık) durum `RandStream.getGlobalStream` nesnesinin `Seed`/`State` özellikleri olarak okunur, `State` aynı yoldan yazılır (çağrı içinde `rng(seed)` varsa önce `reset(akış, seed)`). Oturumdaki ilk okuma `rng` ile, ilk yazma yeni bir `getGlobalStream` okumasıyla karşılaştırılır; tutmazsa ya da bir adım bu sürümde yoksa o oturumda hep `rng` kullanılır. Başka üreteçler ve üreteç türünü değiştiren çağrılar her zaman `rng` ile geçer. Çağrıdaki ilk rastgele işlem tüm durumu baştan kuruyorsa (`rng(tohum, 'twister')`, `rng('default')`, `rng(s)` yapısı; çıktısı kullanılmıyor; yalnız `rng(tohum)` üreteç türünü koruduğu için durumu okur) MATLAB'ın durumu hiç okunmaz; çağrı sonunda durum `getGlobalStream` üzerinden yazılır (önceden okuma + yazma).
- **Derleme:** mrt kütüphanesi, ctrl kütüphanesi (`ctrl/src`) ve C'ye çevrilmiş Control katmanı bir kez `build_mex/<ad>_<mexext>` altına derlenir; yalnız kaynakları değişirse yeniden derlenir. `'Ctrl', false` ile Control katmanı olmadan derlenir (modeller `ctrl:noglue` hatası verir).
- **İş parçacığı güvenliği:** genel durum yok; her çağrı kendi bağlamını kurar.

`ipc_mex_test` deneme fonksiyonlarını bu yolla derler ve her vakayı MATLAB'da ve MEX üzerinden çalıştırıp karşılaştırır: çıktıların türü, boyutu ve bitleri, hata kimlikleri ve iletileri, uyarılar. Süreleri de ölçer. Rapor `matlab/faz1/out/ipc_mex_rapor.txt` dosyasına yazılır. Octave'da (mkoctfile) aynı geçitle 103 vakadan farkların hepsi yukarıdaki Octave farkları ve hata kimlikleriydi. Listenin tamamı Octave'ın yorumlayıcısında 230 ms, MEX ile 9 ms sürdü.

**Denetim:** `tests/m/conv/cv_*.m` dil yapılarını kapsayan deneme fonksiyonlarıdır. `ip_ref_run('donustur')` bunları MATLAB'da çalıştırıp kaydeder. Aynı çağrılar dönüştürülmüş C üzerinde yapılır ve sonuçlar `tests/py/ref_temel_check.py --gen` ile karşılaştırılır.

Octave'a karşı 103 vakanın 84'ü aynı. Kalan 19 vaka Octave'ın MATLAB'dan ayrıldığı yerler; MATLAB verisi gelince kesinleşecek. `cv_yokla.m` MATLAB'a şu dil kurallarını soruyor:

- boş matris/hücre/`1:0` üzerinde `for` (kaç tur döner, döngü değişkeni ne olur);
- `switch`'te harf/sayı karşılaştırması, skaler olmayan ve boş `switch` değeri;
- `if [1 NaN]`, `if {1}`, `&&`/`||`'da skaler olmayan ve boş işlenen;
- boş hücreden `{c{:}}` ve `[c{:}]` boyutu;
- `func2str` metin biçimi;
- `error` biçimlemesi (tek argüman, kimlik + ileti, kimlik benzeri tek argüman);
- devre dışı uyarıda `lastwarn`;
- dil hatalarının kimlikleri.

MATLAB verisi (`ref_donustur.mat`, R2019b) geldikten sonra 137 vakanın 133'ü aynı. Veriden alınan kurallar:

- **Dizin içindeki aralık:** dizin olarak doğrudan yazılan `a:b` (`x(1.5:3)`) tam sayı olmayan uçlarda `MATLAB:colon:nonIntegerIndex` uyarısı verir ve her eleman yuvarlanır (yarıda sıfırdan uzağa). Önce değişkene atanan aralık (`r = 1.5:3; x(r)`) olağan dizin hatasını verir. Dönüştürücü yalnız dizin yerindeki aralıkları `mrt_g_icolon` ile çevirir.
- **Silme:** yalnız sağ tarafı yazıyla `[]` olan `x(...) = []` siler (`mrt_null()`); değeri `[]` olan bir değişken atanırsa "left and right sides have a different number of elements" hatası çıkar. `subsasgn` yerleşiği 0x0 değerde yine siler.
- **Atamada sınıf:** sınıf denetimi dizin denetiminden önce yapılır. Yapıya yapı olmayan değer "Assignment between unlike types is not allowed." verir; hücreye ya da fonksiyon tutamacına `[]` değeri boyut hatası verir. `single` diziye karmaşık değer diziyi karmaşık single yapar; `logical` diziye metin, kodları sıfırdan farklıysa true olarak yazılır.
- **Üs:** `NaN^0` ve `1^NaN` NaN'dır (Coder'ın `rt_powd_snf` kuralı); `x^0.5` yalnız `x > 0` için `sqrt` (`(-0)^0.5` +0).
- **Tam sayı:** tam sayı ile skaler olmayan double işlemi `MATLAB:mixedClasses` verir; `cumsum`/`cumprod` tam sayı sınıfını korur (`sum`/`prod` double); `rem(x, 0)` 0, `mod(x, 0)` x; iki skaler olmayan tam sayı matrisin çarpımı "MTIMES (*) is not fully supported for integer classes. At least one argument must be scalar." verir. Tam sayı kabul etmeyen fonksiyonun R2019b iletisi "Undefined function 'AD' for input arguments of type 'SINIF'." biçimindedir.
- **Fonksiyon tutamacı:** `f(:)` "Input arguments to function include colon operator..." hatası verir.

Kalan fark (Linux, donustur 135/137): karmaşık `int16` (tam sayı diziye karmaşık değer atanınca MATLAB karmaşık tam sayı dizi kuruyor; mrt'de karmaşık tam sayı yok, bilinçli sınır). Eski 4 ulp farkları fdlibm ile, karmaşık sonsuz çarpımındaki NaN sanal kısım MATLAB'ın karmaşık çarpma kuralıyla kapandı (aşağıdaki iki bölüm).

`tests/py/ref_temel_check.py --each` bir hücre çıktısındaki bütün farklı elemanları listeler (varsayılan: ilk fark).

## single ve tam sayı sınıfları; Language Fundamentals denetimi

- **mrt:** `single` ve `int8`…`uint64` değer sınıfları eklendi (`mrt/src/mrt_num.c`). Kurallar MATLAB referansından alındı:
  - tam sayılar en yakına (yarıda sıfırdan uzağa) yuvarlanır ve doyar, NaN → 0;
  - tam sayı ile double/logical/char → tam sayı; iki farklı tam sayı sınıfı ya da tam sayı ile single hata verir;
  - single ile double işlemi double'da hesaplanıp single'a yuvarlanır;
  - int64/uint64 işlemleri tam (53 bitten büyük değerlerde de); 16 haneden uzun `int64(...)` sabitleri tam okunur;
  - `sum`/`prod`/`cumsum`/`cumprod` 'native'/'double'/'default'; `idivide`, bit fonksiyonları, `typecast`, `swapbytes`, `intmax`/`intmin`/`flintmax`;
  - birleştirmede sınıf önceliği: char > tam sayı (soldaki) > single > double > logical.
  Tam sayı kabul etmeyen bir fonksiyon MATLAB'daki gibi tür hatası verir; single girdiler double'da hesaplanıp single'a döner.
- **MATLAB Coder çıktısı:** `tests/py/kg_coder_check.py` kullanıcının ürettiği C paketini derleyip MATLAB referansıyla karşılaştırır: 1212 alan aynı, 9 alan 4 ulp içinde, 26 alan bilinen Coder farkı (dizi sınırı dışına yazarak büyütme; küme fonksiyonlarının sıralı girdi varsayması), 0 FAIL.
- **ipc_c + mrt:** `tests/py/kg_mrt_check.py` aynı .m dosyalarını `ipc_c` ile çevirip MATLAB referansıyla karşılaştırır: kg_matris 456, kg_veri 417, kg_islec 270, kg_dongu 108 alan; 1251/1251 aynı. ASan altında da temiz. Tüm yerleşik fonksiyonlar single, single karmaşık ve tam sayı girdilerle ASan/UBSan altında tarandı (15350 çağrı, bellek hatası yok).
- **MATLAB'da MEX (`kg_mex_test`, R2019b, VS2017):** ilk koşuda 1251 alanın 1244'ü bit bit aynıydı; 7 fark 1 ulp idi. Bunlar giderildi:
  - `linspace`: MATLAB `d1 + (k*(d2-d1))/n1` hesaplıyor, `d1 == -d2` ise `((2k-n1)/n1)*d2` (R2019b MEX raporundaki `linspace(-3.5, 3.5, 11)` ile doğrulandı);
  - karmaşık `abs` ve `hypot`, `angle`/`atan2`: fdlibm'in `hypot` ve `atan2`'si (aşağıdaki fdlibm bölümü);
  - negatif gerçel tabanın kesirli üssü: `exp(y*log(x))` (y = 0.5 için `sqrt`).
  Kalan 1 ulp farkların kaynağı sonradan bulundu: MATLAB temel fonksiyonları fdlibm 5.3 ile hesaplıyor (aşağıda).

## fdlibm: MATLAB'ın temel fonksiyonları

- **Bulgu:** MATLAB R2019b double `exp`, `log`, `log10`, `log1p`, `expm1`, `pow` (`.^`), `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` ve `hypot`'u fdlibm 5.3 ile hesaplıyor (Sun'ın kütüphanesi; Java `StrictMath` bunun birebir kopyası). ref_temel'deki bütün bu fonksiyon sonuçları fdlibm ile bit bit aynı; C kütüphanesininkiler değil. Önceki "vektör matematik kütüphanesi" tahmini yanlıştı.
- **mrt:** `mrt/src/mrt_fdlibm.c` fdlibm 5.3'ün algoritma ve sabitleriyle yazılmış kendi C kodumuz (Sun'ın izin notu korunarak). Fonksiyon başına 14-22 milyon girdide (özel değerler, eşik komşuları, büyük trigonometrik argümanlar, alt normaller, `pow` özel çiftleri) `StrictMath` ile 0 fark. mrt'nin bütün fonksiyonları ve dönüştürücünün tipli C kodu (`mrt_fd_exp`, ...) bunu kullanır. FFT dönüş çarpanları, `rand` ve özel fonksiyonlar (gamma vb.) şimdilik platform kütüphanesinde.
- **MATLAB'ın üstüne kurduğu kurallar (ölçüldü):**
  - `log2(x)`: `[t,e] = frexp(x)`; 2'nin kuvvetinde `e-1`, [1, 1.5) aralığında `log(x)/log(2)`, öteki yerlerde `log(t)/log(2) + e`; `pow2(x)` = `pow(2,x)`; `sec`, `csc`, `cot` = `1/cos(x)` vb.;
  - `(±1)^(±Inf)` = 1 (fdlibm NaN veriyor), `1^NaN` ve `NaN^0` = NaN;
  - tanım kümesi dışındaki gerçel girdiler (`asin`/`acos` |x|>1, `acosh` x<1, `atanh` |x|>1): Kahan'ın "Branch cuts for complex elementary functions" formülleri;
  - karmaşık `tan`/`tanh`: `(tan x + i tanh y)/(1 - i tan x tanh y)` (ve `tanh` için eşi), payda gerçel kısmı 1 olan Smith bölmesiyle; `cot` = 1/`tan`;
  - karmaşık `atanh` Kahan'ın algoritması (gerçel kısım `log1p` ile), `atan(z)` = -i `atanh(iz)`;
  - karmaşık `log`: |z| 1'e yakınken (büyük kısım a, küçük kısım b, 0.5 ≤ a ≤ 1) `log1p((a²-1)+b²)/2`, öteki yerlerde `log(hypot)`; `log2`/`log10` `log|z|`'yi `log2`/`log10` ile;
  - karmaşık `log1p`: |x| < 1 iken `log1p(x²+2x+y²)/2`, öteki yerlerde `log(1+z)`.
- **Sonuç (Linux, ref_temel 0 ulp):** bit bit aynı vaka sayısı 5130'dan 5338'e çıktı (5385 vakadan). Kalanlar: `sind`/`cosd`/`tand`/`asind`/`acosd`/`atand` (MATLAB'ın formülü bilinmiyor: ne `(180/pi)*atan` ne `sinpi` düzeni), karmaşık `expm1` ve karmaşık `power` (1-2 ulp), `gamma` (1 ulp). Bunlar için `ip_ref_run('temel3')` sabit ızgaralarda MATLAB değerlerini toplar.
- **Hız (Linux, glibc ile, çağrı başına):** `exp` 6.8/3.8 ns, `log` 5.6/3.6 ns, `pow` 61/16.5 ns; `sin`, `cos`, `tan`, `atan`, `atan2`, `hypot`, `log1p` aynı. MATLAB da aynı bedeli ödüyor; Coder ise platform kütüphanesini kullanıyor.
- **gamma (1 ulp):** negatif girdide yansıma formülündeki `sin(pi*t)`'yi MATLAB, `sin(t*pi)`'den daha doğru hesaplıyor (x = -0.2497 için doğru yuvarlanmış `sinpi` gerekiyor, ama x = -0.1007'de düz `sin` sonucu tutuyor). Yani MATLAB'ın kendi `sinpi` yordamı var; `temel3`'teki `sinpi`/`cospi` ızgarası bunu ortaya çıkaracak.

## Karmaşık çarpma ve bölme (MATLAB'ın Inf/NaN kuralları)

temel2'deki `karmasik/*` ölçümlerinden (R2019b), `mrt__zmul` ve `mrt_z_div` (mrt_cmath.c):

- Sanal kısmı sıfır olan değer **gerçel**, gerçel kısmı sıfır (sanal kısmı sıfırdan farklı) olan değer **sanal** sayılır. Böyle bir değerin sıfır kısmı çarpıma yalnızca işaretli sıfır katar; `Inf*0` orada NaN üretmez (ör. `(-Inf+0i).*(0+1i)` = `-0 - Inf i`).
- İki gerçel değerin çarpımı gerçel çarpımdır, sanal kısım +0 (`(NaN+0i).*(-0-0i)` = `NaN+0i`).
- İki karmaşık değerin ikisi de sonsuz kısım taşıyorsa ve sonuç NaN çıkarsa, birim kutulanmış çarpımın yönü alınır (`(Inf+Inf i)^2` = `0 + Inf i`).
- Bunların dışında, sonucun bir kısmı NaN ise ikisi de NaN olur (`(NaN+1i)*0.5` = `NaN+NaN i`); toplama ve bölmede böyle bir şey yok (`(NaN+1i)/2` = `NaN + 0.5i`).
- Bölme: gerçel bölende gerçel/sanal bölünenin sıfır kısmı +0; sanal bölende (`i*d`) sonuç `(b/d, (0-a)/d)`; öteki durumlarda Smith algoritması.
- `times`, skaler `mtimes`, `prod`, `cumprod`, küçük tam sayı üslü karmaşık `power` bu çarpımı kullanır. `trapz`/`cumtrapz` MATLAB'ın .m sırasıyla: birim/skaler aralıkta `h*sum(...)/2` ve `h*cumsum(...)/2`, aralık vektöründe `diff(x).'*(...)/2` ve `cumsum(diff(x)/2.*(...))`.
- Karmaşık `log`: |z| = 1'de gerçel kısım -0 (`log(1i)` = `-0 + pi/2 i`); argüman `-((1-a²)-b²)` biçiminde, değeri aynı.
- Sonuç (Linux): temel2 FAIL 31'den 12'ye (karmaşık vakalarda 29'dan 10'a), ref_temel FAIL 11'den 9'a, donustur 133'ten 135'e (cv_ewfn'deki skaler × karmaşık vektör), km bir alan daha. Kalanlar: `(Inf+Inf i)` ile sıfırın çarpımı (MATLAB `0+NaN i` ya da `NaN+0i` veriyor, sıfırların işaretine göre; kural bulunamadı), dış çarpımda BLAS farkı (Linux'taki BLAS, MATLAB'ın MKL'i değil) ve `(Inf-1i).^0.5` sanal kısmının işareti. `temel3`'ün `ozel` bölümü (Inf, -Inf, NaN, ±0, 1, -1, 0.5'in bütün karmaşık birleşimleriyle çarpma, bölme, skaler `mtimes`, iki yönde `prod`/`cumprod`, `power`, `sqrt`, `log`, `exp`, `trapz`) bunları kapatacak.

## Control/Robust modelleri C'de

Dönüştürülmüş kodda `tf`, `ss`, `zpk`, `frd`, `genss`, `uss` ve Control Design blokları (`tunableGain`, `AnalysisPoint`, `ultidyn`, `realp`) birer mrt nesnesidir: sınıf adı, ctrl verisi (ctrl_mex'in verisi) ve öteki özellikler (adlar, birimler, gruplar, `Notes`, `UserData`, `Name`, blok listesi).

- **İşlemler:** modelli her çağrı (`G*K`, `feedback`, `[G 2*G]`, `G(1,2)`, `pole`, `size`, …) ve Control fonksiyonları `matlab/ctrl` katmanının C'ye çevrilmiş haline gider ("Control glue", `ipc_ctrlglue`). Bu katman Faz0/Faz0b'de N4 ile MATLAB'a karşı doğrulanan `ctrl_call` yolunun aynısıdır; C'de `ctrl_mex` doğrudan çağrılır.
- **Özellikler:** `G.InputName`, `G.A`, `T.Blocks.K.Gain.Value = 5` (iç içe atama), `get`/`set`, kısaltılmış ve büyük/küçük harf duyarsız özellik adları MATLAB'daki gibi. Ad yayılımı MATLAB kurallarıyla (`ref_names.mat`): `mtimes`, `series`, `plus`, birleştirme, `inv`, indis, `lft`, `getLoopTransfer`/`getIOTransfer`, `loopsens`.
- **Sürüm:** Control katmanı MATLAB sürümüne göre değişen tanımları (`ctrl_release`) MEX'in çalıştığı MATLAB'ın sürümünden alır.
- **MEX sınırı:** `ipc_obj('in', x)` modeli `ctrl_pack` ile C nesnesinin verisine çevirir, `ipc_obj('out', S)` C nesnesinden `ctrl_unpack` ile MATLAB modelini kurar; varsayılan olmayan özellikler (adlar, gruplar, `Gain.Minimum`, `Location`, `Bound`, …) taşınır.
- **Denetim (Linux):** `tests/py/ref_obj_check.py` Faz0/Faz0b referanslarını (`matlab/ref/out/ref_*.mat`) modeller C nesnesiyken yeniden oynatır: 4472 vaka aynı, 406 vaka bilinen yaklaşık farklar (adım ızgarası, `mussv` ölçekleri, hata kimlikleri; N4'te MATLAB'da denetlendi), 0 FAIL. Örnek amaç/kısıt fonksiyonları (`tests/m/conv_ctrl`) ve dönüştürülmüş Control kodu ASan altında bellek hatası ve sızıntı olmadan çalışıyor; MEX sınırı Octave'da sahte sınıflarla sınandı.
- **MATLAB'da denetim:** `ipc_ctrl_test` örnek fonksiyonları MEX olarak derler, MATLAB ile karşılaştırır (sayılar göreli tolerans ile, modeller sınıf, boyut, adlar, gecikmeler, bloklar ve frekans yanıtıyla) ve her çağrının süresini ölçer. Rapor: `matlab/faz1/out/ipc_ctrl_rapor.txt`.
- **Hız (18.12.2026):** frekans yanıtı (`freqresp`, `evalfr`, `sigma`, gecikmeli modeller) modelin tek seferlik Hessenberg indirgemesi ve nokta başına O(n²) çözümle hesaplanıyor; BLAS/LAPACK çağrısı olmadığı için sonuç her platformda aynı ([faz0b_plan.md](faz0b_plan.md), "Frekans yanıtı çekirdeği"). Gecikmeli modellerin kazanç/faz kesişim aramaları ve Nyquist dolanımı C'de (`ctrl_mex('dcross')`, `ctrl_mex('dwind')`). Linux'ta `cc_gecikme_amac` 10.8 → 4.8 ms ve 16.5 → 5.7 ms. Modellerin MEX sınırında MATLAB nesnesine çevrilmesi (`ipc_obj`) yavaş kalıyor (`model_gc`); Faz2'de çözücü amaç fonksiyonunu doğrudan C'den çağıracağı için bu sınır ortadan kalkacak.
