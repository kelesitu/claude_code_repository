# Faz0b — Toolbox fonksiyonları: plan ve durum

Kaynak: `docs/faz0b_fonksiyon_listesi.md` (ilk parça, 65 satır). Her fonksiyon için iş akışı aynıdır:

1. **Referans:** MATLAB'ın davranışı rastgele sistemlerle sizin makinenizde ölçülür (`ip_ref_run`).
2. **C:** Algoritma C'de yazılır (SLICOT/LAPACK yöntemleri); Linux'ta bağımsız bir uygulamaya (SciPy) karşı birim testi yapılır.
3. **N4:** MATLAB içinde MATLAB'ın kendi sonucuna karşı doğrulanır (`ip_n4_run`).

Girdi ve çıktı türleri MATLAB'daki gibidir (ör. `getBlockValue` statik `ss` döndürür, `tfdata` hücre dizisi döndürür).

## Referans kategorileri

| Kategori | Fonksiyonlar |
|---|---|
| `query` | `ssdata`, `dssdata`, `tfdata`, `zpkdata`, `pole`, `zero`, `tzero`, `damp`, `dcgain`, `evalfr`, `eig(sys)`, `isstable`, `isreal`, `isfinite`, `isempty`, `order`, `size`, `ctrb`, `obsv`, `gram`, `lqr`, `dlqr`, `db2mag`, `mag2db` |
| `freq` | `freqresp`, `sigma`, `bandwidth`, `getPeakGain`, `norm` (2 ve inf), `getGainCrossover`, `allmargin`, `margin` |
| `time` | `step`, `stepinfo` (model ve veri biçimleri) |
| `disc` | `c2d`, `d2c`, `d2d` (tüm yöntemler ve ön bükme), `pade`, `prescale` |
| `loop` | `getLoopTransfer`, `getIOTransfer`, `getSensitivity`, `getCompSensitivity`, `getBlockValue`, `setBlockValue`, `getValue`, `setValue` |

Her kategori sürekli (`Ts = 0`) ve ayrık (`Ts = 0.1`) sistemlerle çalışır. Test kümesi `ss` (SISO, 2×2, 2×3), statik, `tf`, `zpk`, `dss`, `genss`, integratörlü, kararsız, sınırda kararlı, uygun olmayan ve tekrarlı kutuplu modelleri içerir (`matlab/ref/ip_ref_sysset.m`).

## Durum

| # | Fonksiyon | Grup | Durum |
|---|---|---|---|
| 1 | `tunableGain` | nesne | Faz0'da hazır |
| 2–3 | `getLoopTransfer`, `getIOTransfer` | döngü | **Yazıldı** (`getSensitivity`, `getCompSensitivity` dahil; açılışlar, işaret, çoklu konum); ref_loop'un 68 vakası Python'da birebir, N4 bekliyor |
| 4 | `freqresp` | frekans | Verilen `w` ile **yazıldı** (`[H,w] = freqresp(sys,w,units)`; `'Hz'` vb. birimlerde dönen `w` rad/s); otomatik ızgara (`freqresp(sys)`) **yazıldı** (kurallar aşağıda): round-8 kurallarıyla ızgara MATLAB'ınkiyle birebir aynı: round-5 `freq/*_auto` 60 vakanın 49'unda, round-6 `probe/freqgrid` 66 vakanın 56'sında, round-7 `probe2/freqgrid` 248 vakanın 214'ünde (`{wmin, wmax}` aralıkları 20/20), round-8 `probe3/cfreq`+`dfreq` 212 vakanın 104'ünde (sürekli vakaların hepsi; kalan 108'in tamamı ayrık: modu olmayan modeller ve tek reel kutup); kalanlar geçici, N4 bunları `skip` gösterir ve C'nin yanıtını MATLAB'ın ızgarasında karşılaştırır |
| 5–6 | `getBlockValue`, `setBlockValue` | blok | **Yazıldı**: çoklu ad (çoklu çıktı), adsız (struct), `ss`/struct/blok değerleri, boyut hatası `Control:lftmodel:setValue2`, bilinmeyen ad `Control:lftmodel:BlockName3` |
| 7–8 | `getValue`, `setValue` | blok | **Yazıldı**: `getValue(M, struct)`, `setValue(blok, değer)` (sayı veya statik `ss`); `genss` üzerinde `setValue` MATLAB gibi `MATLAB:UndefinedFunction` |
| 9 | `pade` | ayrıklaştırma | `[num, den] = pade(T, N)` ve `G*pade(T, N)` biçimi (cevap 1); tek çıktılı biçim round-6 `probe` ile ölçülüyor |
| 10–12 | `tfdata`, `zpkdata`, `ssdata` | veri | **Yazıldı**; `ssdata` ve `ss(sys,'explicit')` tanımlayıcı modelde açık biçimi verir. Tekil E'de ve uygun olmayan modelin `dssdata`'sında MATLAB durum tabanını iç (bilinmeyen) bir ölçeklemeyle seçiyor; C aynı derece ve aynı G(s) ile kendi tabanını veriyor. N4 bu sonuçları (`ssdata`/`dssdata`/`ctrb`/`obsv`/`step` x) `ip_n4_basis` ile tabandan bağımsız sınar (G/Ç aynı, Co_C = T·Co_M vb.) |
| 13 | `isempty` | sorgu | Faz0'da hazır |
| 14–15 | `isfinite`, `isreal` | sorgu | **Yazıldı**, N4 bekliyor |
| 16 | `istable` | sorgu | `isstable` olarak **yazıldı** (cevap 3) |
| 17–18 | `order`, `size` | sorgu | Hazır (`[ny, nu] = size(sys)` dahil) |
| 19–20 | `permute`, `reshape` | — | Sayısal dizilerde (cevap 4): Faz1 dönüştürücüsünün işi |
| 21–29 | `feedback`, `connect`, `sumblk`, `series`, `parallel`, `append`, `blkdiag`, `inv`, `lft` | bağlantı | Faz0'da hazır |
| 30 | `c2d` | ayrıklaştırma | **Yazıldı**: zoh, foh, impulse, tustin (ön bükmeli), matched (SISO `zpk`); tanımlayıcı modeller (tustin E'yi korur), `zpk` tustin sıfır/kutup eşlemesiyle; `genss` MATLAB gibi reddediliyor; seçenek nesnesi (`c2dOptions`) kabul ediliyor |
| 31–32 | `d2c`, `d2d` | ayrıklaştırma | **Yazıldı**: `d2c` zoh/tustin/matched, `d2d` zoh/tustin (ön bükmeli); MATLAB'ın negatif reel kutup eklemesi dahil (aşağıda); MIMO tf/zpk girdiler MATLAB gibi eleman eleman; hata kimlikleri (`ZOHConversion1`, `d2c04/05/10`, `MatchedMethodRequiresSISOModel`) aynen |
| 33 | `prescale` | ölçekleme | **Yazıldı** (`[sys2, info] = prescale(ss[, {fmin, fmax}])`, `sys2.Scaled = true`): ölçekli model her zaman aynı G(s); birinci dereceden model MATLAB gibi ölçeklenmez (round 7). MATLAB'ın SL/SR kuralı bulunamadığından C kendi kuralını kullanır: banttaki (ya da kutupların çevresindeki) frekans yanıtı hata sınırını en aza indiren 2'nin kuvveti ölçekleme (aşağıda); `RelAcc` bu sınır. SL/SR MATLAB'ınkinden farklı olabilir, N4 farkı `skip` gösterir. Kullanım: kötü koşullu modellerde, özellikle kararlılık sınırına yakın ve çalışma bandı verildiğinde doğru frekans/kararlılık analizi (cevap, round 6–8) |
| 34–35 | `minreal`, `sminreal` | sadeleştirme | Hazır; `ss` için MATLAB'ın derece kararları round-5 verisinden çıkarıldı (aşağıda), round-6 `probe` ile farklı derecelerde sınanıyor |
| 36–37 | `step`, `stepinfo` | zaman | **Yazıldı**: `[y,t,x] = step(sys)`, `step(sys,Tf)`, `step(sys,t)` (t 0'dan başlayan eşit aralıklı); `stepinfo` model ve veri biçimleri, `SettlingTimeThreshold`/`RiseTimeLimits` seçenekleriyle. Zaman adımı kuralları ölçüldü (aşağıda); otomatik ufkun uzunluğu geçici (round-6 `probe/timegrid` ile ölçülüyor), N4 bu farkı `skip` olarak gösterir. Tekil E'li tanımlayıcı modelde x tabanı MATLAB'ınkinden farklı (round-6 `probe`) |
| 38 | `sigma` | frekans | Verilen `w` ile **yazıldı** (tip 0–3); otomatik ızgara (`sigma(sys)`, `sigma(sys,[],tip)`, `sigma(sys,{wmin,wmax})`) **yazıldı**, kurallar ve geçici kısımlar `freqresp` ile aynı (cevap 2) |
| 39–40 | `evalfr`, `dcgain` | frekans | **Yazıldı** |
| 41 | `bandwidth` | frekans | **Yazıldı**: DC kazancına göre ilk düşüş kesişimi (MATLAB ile 1e-13); SISO değilse `FirstArgSISOModel`; sonsuz DC kazancında NaN, düşüş yoksa Inf; DC kazancı 0 durumu round-6 `probe` ile ölçülüyor |
| 42 | `getPeakGain` | frekans | **Yazıldı** (tol, `[fmin fmax]` bandı, 2 çıktı); Bruinsma–Steinbuch + tepe cilalama |
| 43 | `getGainCrossover` | frekans | **Yazıldı**: en büyük tekil değerin kesişimleri (MIMO'da da; veriyle doğrulandı), sütun vektörü; tanımlayıcı/uygun olmayan modeller dahil; MATLAB ile 4e-14 |
| 44 | `norm` | frekans | H2 ve `Inf` (`'inf'`, tol, `[ninf, fpeak]`) **yazıldı**; tanımlayıcı ve uygun olmayan modeller dahil |
| 45–46 | `db2mag`, `mag2db` | sayısal | **Yazıldı** |
| 47 | `pole` | kök | **Yazıldı** |
| 48–50 | `zero`, `damp`, `tzero` | kök | **Yazıldı**: `tzero` (2 çıktı, `(A,B,C,D[,E])` biçimi), `zero` (SISO'da kazanç), `damp` (3 çıktı) |
| 51–52 | `allmargin`, `margin` | frekans | **Yazıldı**: tüm kazanç/faz/gecikme payları, w = 0 ve w = ∞ (ayrıkta Nyquist) uçları, MIMO'da döngü-döngü (diğer döngüler kapalı), `Stable`; `margin` |log GM| ve |PM| en küçüğünü seçer, SISO değilse `margin1`. 52 durumun hepsinde yapı aynı; değerler MATLAB'ın kendi yaklaşıklığı kadar (≤1e-3) farklı (aşağıda) |
| 53–54 | `lqr`, `dlqr` | tasarım | **Yazıldı** (Riccati: sıralı Schur / QZ) |
| 55 | `gram` | tasarım | **Yazıldı** (`c`, `o`, `cf`, `of`) |
| 56–57 | `ctrb`, `obsv` | tasarım | **Yazıldı** |
| 58–65 | `isinf`, `isnan`, `any`, `all`, `min`, `max`, `svd`, `eig` | sayısal | Sayısal dizilerde Faz1 dönüştürücüsünün işi; `eig(sys)` referansla kontrol ediliyor |

"Yazıldı": C'de var, SciPy/NumPy'ye karşı birim testi geçti (`tests/py/test_analysis.py`, 2470 kontrol); round-5 N4 farkları düzeltildi (aşağıda), tekrar N4 bekleniyor.

## Analiz noktası işlemleri (round-5 verisinden)

AnalysisPoint kanalı c'nin girişi z_c (modelden gelen), çıkışı w_c (modele giren) olsun. Noktadaki sinyal w_c = (kapalıysa z_c, açıksa 0) + enjeksiyon.

- **Sonuç:** Hepsi aynı blokları ve durumları koruyan `genss` döndürür; durum sayısı girdiyle aynıdır (sminreal yok). Açılan kanallar AP bloğunun `Open` bayrağıyla işaretlenir; bloğun değeri `diag(~Open)` olur. `getValue` de bunu kullanır.
- **`getLoopTransfer(T, konum, işaret, açılışlar)`:** Konum ve açılışlar açılır, d w'ye eklenir, z ölçülür. `+1` (varsayılan) L = d→z, `-1` ise −L verir.
- **`getSensitivity`:** d→w = (I − L)⁻¹. **`getCompSensitivity`:** d→z = S − I. İkisinde de konum blokta `Open` işaretlenir ama döngü M'nin içinde kapalı tutulur (MATLAB'ın H'si de böyle).
- **`getIOTransfer(T, giriş, çıkış, açılışlar)`:**
  - Adlar önce modelin giriş/çıkış adlarında aranır, yoksa AP konumunda.
  - AP girişi w'ye enjeksiyondur; AP çıkışı noktaya gelen z sinyalini ölçer (açık olsa da).
  - Yalnız açılışlar açılır.
- **Adlar:** `'u'` tam ad, yoksa `u(1)`, `u(2)`… kanallarının hepsi. Bilinmeyen ad `Control:lftmodel:getTransfer91` hatası verir.
- **Katlanmış değer:** `getLFTModel`, ayarlanabilir bloğun değerini modelin kurulduğu andaki haliyle H'ye katlar; `setBlockValue`'dan sonra bu güncel değer değildir. `ctrl_pack`, adayları (`getLFTModel`'in ek çıktıları, güncel değer, sıfır) iki frekansta `getValue` ile doğrular ve uyanı kullanır.

## Cevaplar (round 5)

1. **`pade`:** `[num, den] = pade(T, N)` ve modellerle çarpım biçiminde `pade(T, N)` kullanılıyor. Gecikmeli model nesnesi gerekmiyor.
2. **Izgaralar:** Hem MATLAB'ın otomatik ızgarası hem kullanıcı ızgarası kullanılıyor; otomatik ızgara kuralları (`freqresp`, `sigma`, `step`) taklit edilecek.
3. **`istable`:** `isstable`.
4. **`permute`, `reshape`:** Sayısal dizilerde.

## Round-5 N4 düzeltmeleri

- **Tanımlayıcı modeller (tekil E):** Wong dizileri + SVD rank kararlarıyla açık biçime indirgeme (`ctrl_ss_explicit`, `ctrl/src/ctrl_descr.c`); uygun olmayan (improper) modeller ayırt ediliyor. `ctrb`, `obsv`, `gram`, `norm`, `getPeakGain`, `tzero`, `c2d` bunu kullanıyor; MATLAB'ın hata kimlikleri (`NotSupportedSingularE`, `NotSupportedImproperIZF`, `norm3`) aynen veriliyor.
- **`c2d`:** `impulse` yönteminde MATLAB sürekli D'yi atar (`Dd = T·C·B`); tustin tanımlayıcı modelde E'yi korur; `zpk` için sıfır/kutuplar doğrudan eşlenir (MATLAB ile 1e-16 düzeyinde aynı).
- **Tepe kazancı:** Sınırda kutup (eksende ya da z = −1'de) varsa MATLAB gibi o frekansta değerlendirme; uygun olmayan sürekli modelde `Inf`.
- **`minreal` (ss):** MATLAB'ın derece kararlarına uyan kural (aşağıda); hiçbir durum atılmıyorsa model değiştirilmeden döner (MATLAB gibi).
- **Hata/sınıf kontrolleri:** `ctrb`/`obsv`/`gram` için tf/zpk girişi, `zero` (SISO olmayan modelde 2 çıktı), `lqr(tf, ...)` argüman sayısı, `gram(genss)`.
- **Betik:** `query/flags` kurulum hatası (MATLAB NaN/Inf içeren `ss`'yi oluşturmuyor) giderildi: oluşturmanın kendisi ölçülüyor.

## Round-6 N4 düzeltmeleri

- **Kurucular:** NaN/Inf içeren `ss` MATLAB gibi `Control:ltiobject:ssProperties6` hatası verir; paydası sonlu olmayan `tf` MATLAB gibi NaN/1 (derece 0) olur; karmaşık veri (kurucu argümanı ya da karmaşık `ss`/`tf`/`zpk` nesnesi) `ctrl:unsupported` (C yalnızca gerçel modelleri destekliyor).
- **`getPeakGain(sys, tol, [fmin fmax])`:** uygun olmayan sürekli modelde sonlu bant içindeki tepe (MATLAB gibi sonlu).
- **Tekil E / uygun olmayan modelin durum tabanı:** MATLAB'ın açık biçimi (Schur tümleyeni + E11⁻¹ + 2'nin kuvvetleriyle köşegen benzerlik, bazen permütasyon/dönme) ve uygun olmayan `tf`'nin tanımlayıcı gerçeklemesi (s^k zinciri + payda eşlik matrisi, sonra iç ölçekleme) MATLAB'ın belgelenmemiş iç ölçeklemesine bağlı; LAPACK `dggbal` ve SLICOT `TG01AD` (taban 10) kaynağı değil. C aynı derece ve aynı G(s)'yi veriyor; N4 bu durumları tabandan bağımsız sınıyor (`ip_n4_basis`).
- **`step`/`stepinfo` zaman adımı:** kanal bazında mod önemi, kararsız modelde kararlı modların referans alınması, hafif sönümlü modlarda π/(10·|λ|) sınırı, `Tf`'de 5e4 aralık sınırı, yalnızca sönümsüz modelde 5000 adım (aşağıda). `probe/timegrid`'in 11 FAIL'i ve `time`'ın tamamı geçiyor; kararlı ufuk uzunluğu hâlâ geçici (skip).
- **`allmargin`/`margin`/`bandwidth`:** `probe/margin`'in 8 FAIL'i giderildi (PM aralığı, w = 0 kesişimi, DM = 0 @ Inf yalnızca kararlı kapalı çevrimde, DC kazancı 0'da bant genişliği Inf, kare olmayan modelde MATLAB'ın hata kimliği).
- **`minreal` (ss) eşik kararları:** `probe/minreal_rule`'un 12 FAIL'i MATLAB'ın eşiğe yakın (bağlaşım ≈ 1e-6…3e-6) kararları; PBH, merdiven (staircase) ve norm tabanlı eşik formüllerinin hiçbiri MATLAB'ın kararlarını ayıramıyor. C'nin kuralı değişmedi (round-5'in 40 durumu geçiyor); eşik bölgesinde derece farklı olabilir, G(s) farkı tolerans düzeyinde.
- **Otomatik frekans ızgarası (`freqresp(sys)`, `sigma(sys)`):** round-5 `freq/*_auto` ve round-6 `probe/freqgrid` verisinden çıkarıldı (kurallar aşağıda). round-5'in 60 otomatik ızgara vakasının 22'si birebir (önceki geçici kuralla 12; sürekli zamanda 30'un 20'si); `probe/freqgrid` 42 pass, 24 skip, 0 FAIL. Açık kalanlar: birbirine yakın iki rezonans (MATLAB birinin bazı inceltme noktalarını atıyor), uygun olmayan modelin odağı (MATLAB'ınki daha dar), `two_far` (zayıf hızlı mod), katlı kutbun MATLAB'da yuvarlanması (taban ~1e-6 kayıyor), ayrık zaman ızgarası. N4 bu durumlarda C'nin yanıtını MATLAB'ın ızgarasında karşılaştırır, ızgara farkını `skip` olarak yazar.
- **`prescale`:** Kullanıcı ölçekli modelin matrislerini kullanıyor (cevap, round 6). MATLAB'ın SL/SR kuralı round-6 verisiyle de çıkarılamadı: odak bandına bağlı (frekansa bağlı bir eniyileme), B·10^e ile C·10^−e aynı SR'yi veriyor (B/C yalnızca seviyeyi √β ile kaydırıyor), dengeleme ailesinin en iyisi 55 vakanın 10'unda birebir. C'nin ölçekli modeli aynı G(s)'yi ve frekans analizinde aynı sonuçları veriyor, matris elemanları farklı.

## Round-7 sonuçları

- **453 FAIL'in kaynağı:** `matlab/ctrl/ctrl_pack.m`'de (MATLAB tarafı) eşlenik kapalılık kontrolü `&&`'ye vektör veriyordu; MATLAB bunu reddediyor (Octave kabul ediyordu), bu yüzden karmaşık kökü olan her `zpk` işleneni hata veriyordu. Skaler işlenenle düzeltildi; C hesaplarında değişiklik gerekmedi.
- **`prescale`:** Birinci dereceden modelde MATLAB ölçekleme yapmıyor (SL = SR = 1, `Freqs` boş; `probe2/prescale/n1_*`); C de öyle. İkinci dereceden modellerde kural hâlâ bulunamadı (geçici). Cevap: `prescale` frekans yanıtı için kullanılıyor; C'nin ölçekli modelinin G(s)'si aynı olduğundan frekans yanıtı da aynı.
- **Otomatik frekans ızgarası:** `tf`/`zpk` odağı sapma kuralıyla (0.0548, √10 pay), inceltme yarı genişliği 0.325 onluk, yakın rezonansta 0.99 çarpanı, rezonans eşiği ζ < 0.5 − 1e-15 (MATLAB 0.5 − 2.4e-15'te inceltiyor, 0.5 − 1.1e-16'da inceltmiyor), sönümsüz modun merkezi wr·10^−√eps, `{wmin, wmax}` aralık kuralı, ayrık ızgaranın tabanı/kuyruğu/odağı (aşağıda). Birebir oranlar yukarıdaki tabloda.
- **`step` kararlı ufku:** MATLAB'ın örnek sayısı (n − 1) dt'den bağımsız bir kafeste: ≈ 103 + 11.5k (103, 114, 126, 138, 149, 161, 172, 195, 206, 218, 229, …, 356, 368, 402, 632, 644, 724, 839, 885, 1207, 1230); seçim ölçütü hata toleransı, %2 oturma zamanının katı ya da modal zarf değil. Geçici kalıyor (N4 `skip`).

## Round-8 sonuçları

- **`step` ufku:** MATLAB kararlı yanıtı 10 örneklik bloklarla izliyor; yanıtın oturduğu blok k ise `step` floor(1.15·10k) adım döndürüyor (tam olarak bu ifade; 11.5k, k = 10, 18, 20'de tutmuyor), `stepinfo` ise 10·max(ceil(4k/3), k + 5) örnek üzerinde çalışıyor. Ölçülen 141 `step` uzunluğunun ve tekdüze yanıtlardaki her `stepinfo` ufkunun hepsi bu biçimde; ayrık modellerde de aynı (en az n − 1 = 20). Ayrık statik model: floor(1/Ts) + 1 örnek, en az 2. k'nın oturma ölçütü bulunamadı; geçici iki rejimli kural (kanal başına en büyük hatanın 0.008'i; tek baskın reel modlu sürekli kanalda 5e-4) 141 uzunluğun 96'sında birebir. `stepinfo` artık MATLAB'la aynı ufku kullanıyor (`so_z0.95`'in Overshoot = 0'ı da böylece tutuyor); MATLAB'ın PeakTime'ından sonra bulunan aşma N4'te `skip`.
- **Otomatik frekans ızgarası:** `tf`/`zpk` odağı en küçük kökün kesin olarak altındaki 10'un kuvvetinden en büyüğün kesin olarak üstündekine (√10 payı yerine); ardışık modlar arasında 3.5 onluktan büyük boşlukta taban w1·10^1.75 çevresinde inceltilir, w1·10^1.5 ve w1·10^2 eklenir; ilk 4 onluk boşluğun ötesindeki modlar odaktan çıkar; inceltme yarı genişliği 0.3257 (veri [0.32536, 0.32612) aralığına oturtuyor). Birebir oranlar yukarıdaki tabloda; `probe3`'teki sürekli vakaların hepsi tutuyor.
- **`prescale`:** Kullanıcının amacı (kötü koşullu, kararlılık sınırına yakın modellerde doğru kararlılık analizi; bant çoğunlukla veriliyor) doğrultusunda MATLAB'ın kuralını kopyalamak yerine frekans yanıtı hata sınırını doğrudan en aza indiren bir kural yazıldı (algoritma notlarında). Örnek (en büyük `RelAcc`, ölçeksiz / dengeleme / yeni): n = 60 rezonans zinciri 4.7e3 / 1.0e-7 / 4.3e-8; sınıra yakın n = 4 model 1.5e10 / 1.4e-13 / 1.1e-13. n = 200'de 0.05 s.

## Algoritma notları

- **Lyapunov (`gram`, `norm(sys,2)`):** Bartels–Stewart; sürekli için LAPACK `dtrsyl`, ayrık için Schur biçiminde blok geri yerine koyma. Cholesky çarpanı üst üçgen R, W = R'R.
- **Riccati (`lqr`, `dlqr`):** Sürekli: Hamilton matrisinin kararlı Schur alt uzayı (`dgees` + `dtrsen`). Ayrık: simplektik demetin birim çember içindeki öz alt uzayı (`dgges` + `dtgsen`). Kararlı çözüm yoksa hata.
- **`expm`:** Ölçekleme ve kareleme, Padé 3/5/7/9/13 (Higham 2005).
- **`c2d`:** zoh/foh/impulse genişletilmiş matrisin üsteli ile; tustin (ön bükmeli) kapalı formülle (MATLAB'ın ölçeklemesiyle: `Bd = 2(cI−A)\B`, `Cd = c·C(cI−A)⁻¹`; eleman eleman aynı). Sonuç sınıfı girdinin sınıfıdır.
- **`logm`:** Karmaşık Schur biçiminde ters ölçekleme ve kareköklem (‖T−I‖₁ ≤ 0.25'e kadar karekök), 8 düğümlü Gauss–Legendre Padé; köşegen özdeğerlerin logaritmasıyla yazılır. SciPy ile 1e-15 düzeyinde aynı.
- **`d2c`/`d2d` zoh:** MATLAB'ın kuralı: A `dgebal('S')` ile ölçeklenir, gerçel Schur biçiminde her negatif reel 1×1 blok için bir durum eklenir (değeri λ, bağlaşım δ = 10·√eps·|λ|), sonra `logm([[A B];[0 I]])/Ts`. Bu bağlaşım logm'yi kötü koşullu yapar (koşul ~π/δ): matrisler ~1e-7, yanıt ~1e-9 farklıdır; N4 yalnızca bu eklemenin olduğu durumlarda 1e-6 toleransı kullanır ve gerçek hatayı bilgi olarak yazar. `d2d` oranı tamsayıysa `M^q` (ikili üs alma, eleman eleman aynı), değilse `expm(r·logm(M))`. z = 0'da kutup → `ZOHConversion1`.
- **`d2c`/`d2d` tustin:** Kapalı formüller (açık ve tanımlayıcı), MATLAB ile eleman eleman aynı; `zpk`'da kökler eşlenir, fazla kutuplar s = c'de sıfır verir.
- **matched:** z = exp(sTs) / s = log(z)/Ts; çift katlı negatif reel kökler log|r|/Ts ± iπ/Ts çiftine gider; `c2d` np − nz − 1 tane z = −1 sıfırı ekler. Kazanç s = 0'da, kök s = 0'daysa s0 = 1e-3/Ts'de eşlenir (yalnızca Ts = 0.1 verisi var; round-6 `probe` başka Ts ile ölçüyor).
- **Kazanç kesişimleri (`getGainCrossover`, `bandwidth`, faz payı):** σ, G(jω)'nın tekil değeri ⇔ jω (ayrıkta e^{jωTs}) doğrusal bir demetin özdeğeri (x, dual durum, v, u değişkenleriyle; ters alma yok, tanımlayıcı/uygun olmayan modelleri de kapsar). Eksen (birim çember) üzerindeki adaylardan σ_max'ın gerçekten g olduğu frekanslar tutulur, sekant adımlarıyla cilalanır. DC kazancı tam g ise MATLAB gibi yuvarlama düzeyinde küçük bir frekans verir.
- **`allmargin`:** Faz kesişimleri G(s) − G(−s)'in sanal eksendeki sıfırları (ayrık modeller çift doğrusal dönüşümle sürekliye taşınır). Uçlar sıfır/kutup sayımından: s = 0'da z0 sıfır, p0 kutup varsa faz açı(c) + 90(z0 − p0)'a, ∞'da göreli derece r ile açı(k) − 90r'ye gider; −180'e (mod 360) giderse orada GM (1/|G|, 0 veya Inf). Gecikme payı (PM ≥ 0 ? PM : PM + 360)/ω (ayrıkta örnek sayısı). PM [−180, 180) aralığında. MATLAB'ın ek girdileri: |G(∞)| > 1 ve kapalı çevrim kararlıysa (ayrıkta da besleme terimi) DM = 0 @ Inf; ayrıkta nominal kapalı çevrim kararlı ama bir örnek gecikmeyle kararsızsa DM = 1 @ π/Ts. |G(0)| = 1 olan modelde (ör. büyük D) yuvarlama düzeyinde bir frekanstaki kesişim w = 0'da PM = −180, DM = Inf olarak verilir (round-6 `probe/margin`). Kare olmayan modelde MATLAB'ın hatası `Control:analysis:allmargin1`.
- **`bandwidth`:** DC kazancı 0 ise Inf, sonsuzsa NaN (MATLAB gibi, round-6 `probe/margin/bw_dc0`).
- **MATLAB'ın margin doğruluğu:** MATLAB kesişimleri bir toleransa kadar iyileştiriyor: örneğin `tf(5, conv([1 -1],[1 4]))`'te kesin ωc = 0.716853, MATLAB 0.716457 (|G| = 1.0002). C kesin değeri verir; N4 margin'leri 5e-3 bağıl (1e-4 mutlak) toleransla karşılaştırır ve farkı bilgi olarak yazar. fmincon'un sayısal türevleri için kesin (pürüzsüz) değer daha uygundur.
- **`step` (yanıt):** Model açık biçime çevrilir; sürekli modelde dt ile ZOH `c2d` (basamak girişi için kesin), sonra x(k+1) = A x(k) + B, y = C x + D, x(0) = 0. C sonuçları expm/özyinelemeyle 1e-10 içinde aynı; MATLAB'ın açık ızgarasındaki değerleriyle de aynı.
- **`step` zaman ızgarası (ölçülen, round-6 ile düzeltildi):** Modların basamak kalıntısı her kanal (i, j) için |(C v)_i||(w B)_j|/|λ|. Bir mod, bir kanalda o kanalın kararlı modlarının en büyük kalıntısının 0.12 katından büyükse önemlidir (eşik veride 0.1 ile 0.146 arasında; kararsız modelin hızlı kararlı modu ve zayıf kanalın modu önemli sayılır). T = ln(100)/σ_min (önemli, sönümsüz olmayan modlar; kararsızlar dahil), sönümsüz mod varsa ×100. Otomatik: dt = min(T/100, ln(100)/(50·σ_max), π/(10·ω_max)); ω_max hafif sönümlü (ζ < 0.2; veride 0, 0.05, 0.1 kullanılıyor, 0.291 kullanılmıyor) önemli karmaşık modların en büyük |λ|'sı (sönümsüzler dahil). `Tf` verilince dt = Tf/round(Tf/min(Tf/100, aynı sınır)), en çok 5e4 aralık. Statik model: dt = 0.01, 50 örnek (`Tf` ile Tf/100, 101 örnek; ayrıkta floor(1/Ts) + 1, en az 2). Özvektör tabanı kötü koşulluysa (cond > 1e8) dt = 0.01. Yalnızca sönümsüz modlar: dt = π/(10·ω_max) ya da 0.01, 5000 adım. Sönümsüz modda ufuk T, en çok 5000 adım. Ayrık: dt = Ts, `Tf` ile floor(Tf/Ts)+1 örnek, sınırda 100001. Kararlı ufuk (yapısı ölçüldü, round 8): yanıt 10 örneklik bloklarla, oturduğu k. bloğa kadar izlenir; `step` floor(1.15·10k) adım (sürekli en az 100, ayrık en az 20), `stepinfo` 10·max(ceil(4k/3), k + 5) örnek. **Geçici:** k'nın oturma ölçütü (kanal başına en büyük hatanın 0.008'inin dışında kalınan son örnek; sürekli modelde tek baskın reel modlu kanalda 5e-4, "baskın": başka hiçbir kalıntı en büyüğün 0.032'sine ulaşmıyor; settling'e bağlı 96 sürekli ufkun 63'ünde birebir, 80'inde bir blok içinde) ve kararsız ufuk (1e25 büyüme). `stepinfo` MATLAB'ınkiyle aynı ufukta çalışır; ufka bağlı alanlar (tekdüze yanıtta Peak/PeakTime, MATLAB'ın PeakTime'ından sonra bulunan aşma) N4'te `skip`.
- **`stepinfo` (ölçülen, ufuktan bağımsız alanlar 1e-12 düzeyinde aynı):** Yükselme y(1)'den itibaren doğrusal aradeğerle; oturma bandı ST·max|y − yf|, oturma zamanı aradeğerle (ayrıkta sonraki örnek); aşma/altına inme 0 ve yf'ye göre; SettlingMin/Max %90 kesişiminden sonra; Peak = max|y| ilk görüldüğü yerde, PeakTime ızgara zamanı. Veri biçiminde yfinal = y(end), t verilmezse 1:ns. Kararsız modelde (1e-9 payıyla) alanlar NaN, Peak/PeakTime Inf. Yapı boyutu model biçiminde ny×nu, veri biçiminde K×1 (y ns×K) ya da 3-B y için ny×nu.
- **`prescale` (C'nin kuralı, round 8):** Birinci dereceden model ölçeklenmez (MATLAB gibi, round 7). Ölçekli veriden H(jω) = C(jωE − A)⁻¹B + D hesaplanırken bağıl hata ≈ eps·ρ(ω), ρ = (‖CR‖‖zE − A‖‖X‖ + ‖CR‖‖B‖ + ‖C‖‖X‖)/‖H‖ (Frobenius; R = (zE − A)⁻¹, X = RB, z = jω ya da e^{jωTs}). Amaç J = Σ_ω log ρ(ω)²; J ölçeklerin log2'sinde dışbükey. Başlangıç: açık modelde TB01ID benzeri `dgebal` dengelemesi (`[A B; 2C 0]`, A'nın köşegeni hariç, SL = 1/SR), tanımlayıcı modelde TG01AD benzeri satır/sütun normu dengelemesi. Ardından koordinat iniş (her durum için ×2/÷2 adımları; tanımlayıcıda sol ve sağ ayrı) J azalmayana kadar; sonuç 2'nin tam kuvvetleri, yani ölçekleme yuvarlama hatası eklemez. Deneme frekansları: bant verilince bant üzerinde onlukta 4 nokta, yoksa [min|kutup|/10, max|kutup|·10]; en çok 96, ayrıkta en çok π/Ts; tekil frekanslar atlanır. `Freqs` MATLAB'daki gibi (bandın onlukları; bant yoksa 1e-5 … 1e3, 2e4), `RelAcc` = eps·ρ bu frekanslarda (tekilse Inf). Σ log ρ yerine yumuşak en büyük (log Σρ²) denendi: kötü durum sınırı için medyanı bozuyordu.
- **Otomatik frekans ızgarası (ölçülen, `ctrl_fgrid.c`):** Dinamikler: `ss`'nin `sigma`'sı kutuplar + değişmez sıfırlar; `tf`/`zpk`'nın `sigma`'sı ve her modelin `freqresp`'i her G/Ç çiftinin sıfır ve kutupları (`ss` için `zpk(sys)`). Her kök bir mod (ayrıkta s = log(z)/Ts): ωn = |s|, ζ = −Re s/ωn; s = 0, z = 0 ve sonsuz kökler mod değil.
  - *Sürekli taban:* `logspace(log10(ωmin/50), log10(50·ωmax), ceil(15·onluk))`.
  - *Odak:* `tf`/`zpk`: her G/Ç çifti için |G(jω)/G_asimptot(jω) − 1|'in 0.0548'i aştığı ilk (alçak frekans asimptotuna göre) ve son (yüksek frekans asimptotuna göre) frekans arası, en az en küçük kökün kesin olarak altındaki 10'un kuvvetinden en büyüğün kesin olarak üstündekine (round 8); `ss`: her mod fazının iki asimptottan 3°'den fazla uzaklaştığı band (T = tan 3°; reel ωn·T … ωn/T; karmaşık çift ωn·u … ωn/u, u = (√(ζ² + T²) − |ζ|)/T). Zarf 10'un kuvvetlerine genişletilir, dışındaki taban noktaları atılır, içindeki her onluk eklenir. Ardışık iki modun doğal frekansları arasındaki ilk ≥ 4 onluk boşluğun ötesindeki modlar odaktan çıkar (taban onları tutar).
  - *Boşluk* (round 8): ardışık modlar arasında 3.5 onluktan büyük boşlukta (alttaki w1) w1·10^1.75'in 0.3257 onluk yakınındaki taban noktaları atılır, w1·10^1.5 ve w1·10^2 eklenir.
  - *Rezonans* (ζ < 0.5 − 1e-15): ωr = ωn√(1 − 2ζ²) (ayrıkta birim çember üzerindeki tepe) ve ωr·10^(±d_k), d_k artımları a·q^(i−1), a = 0.7√|ζ|/N, q = 1 + (1 − 0.7√|ζ|)/(0.30103·N), d_k ≤ 0.3257 (|ζ| en az 0.005); kapsanan taban noktaları atılır. İki rezonansın noktaları çakışırsa, diğerinin o aralıktaki adımı bu adımın 0.99 katından küçükse nokta atılır. Sönümsüz modun merkezi ωr·10^−√eps.
  - *`freqresp` (sürekli SISO):* fazın durağan olduğu frekanslar ve sanal eksendeki köklerin frekansları eklenir. Mod yoksa [0.1, 10]'da 40 nokta ve 1.
  - *Aralık `{ωmin, ωmax}`:* `linspace` N = max(15, min(40, ceil(40/onluk))) nokta/onluk, uçlar korunur; aralığa düşen rezonans noktaları (N ile; N > 15'te ofsetler N = 15'in son ofsetiyle sınırlı), merkez aralık dışında da olabilir; onluk eklenmez.
  - *Ayrık:* ωN = π/Ts; ωN'den hızlı reel modlar ωN sayılır. Taban `linspace(log10(ωmin/50), log10(ωN/2), ceil(N·onluk))` (N aralıktaki gibi), ardından ωN·2^(−k/5), k = 4…0 (ωN korunur). Odak alt ucu: bir G/Ç çiftinin |G(e^{jωTs})/G(1) − 1| > 0.0548 olduğu ilk frekansın altındaki onluk (z = 1 kökleri hariç; `ss` için de; odak yoksa mod bandlarının alt ucu), en çok ωN/100'ün altındaki onluk. Üst uç ceil(log10 ωmax + 0.5); ωN'ye bir onluktan yakınsa ωN'ye kadar, değilse üstündeki noktalar atılır. Rezonans noktaları N ile, ωN'nin üstünde yok.
  - *Geçici (yalnızca ayrık modeller):* modu olmayan modeller (statik, integratör, gecikme: MATLAB birkaç 10 kuvveti veriyor), tek modu Nyquist'in ötesinde olan model (−0.6 … 0 arasında tek reel kutup: MATLAB'ın tabanı 0.1 rad/s'den onlukta 20 noktayla başlıyor), yavaş bir modun yanında integratör (`int_fo`: taban ~0.11 onluk aşağıda), ayrık modellerde boşluk kuralları ve bir ayrık `ss` (ss1); sabitler veride dar aralıklara oturuyor: 0.0548 ∈ 0.0542…0.0554, 0.99 ∈ 0.989…0.991, 0.3257 ∈ [0.32536, 0.32612), kök payı (0, 0.26] onluk, boşluk eşikleri (3.477, 3.699] ve (3.996, 4] onluk.
- **`tzero`:** Emami-Naeini & Van Dooren indirgemesi (SVD ile rank kararları), ardından ikili sistemde aynısı; kalan kare demetin sonlu genelleştirilmiş özdeğerleri. Normal rank ikinci çıktıdır.
- **`norm(sys, Inf)`, `getPeakGain`:** Bruinsma–Steinbuch (Hamilton matrisinin sanal eksen özdeğerleri), sonra altın oran aramasıyla tepe frekansında cilalama; ayrık modeller çift doğrusal dönüşümle. Kararsız modelde MATLAB gibi L∞ normu; kararlılık sınırındaki kutupta `Inf`. Uygun olmayan sürekli modelde bant verilmezse `Inf` (∞'da), sonlu bant verilince bant içindeki tepe (logaritmik ızgara + sonlu kutup frekansları + altın oran cilası; round-6). MATLAB sonucu yalnızca kendi toleransı (%1) kadar doğru olduğundan N4 bu fonksiyonlarda %1'e kadar farkı ayrıca bildirir.
- **`minreal` (ss):** Her özdeğer kümesi (1e-6 içinde) için PBH testi: `[A − λI, B]`'nin eşik altındaki en küçük tekil değerleri (küme katlılığı kadar) kontrol edilemeyen yönleri verir; eşik `10·tol·(‖A‖₁ + ‖B‖₁)` (gözlenebilirlik için ikili). Önce gözlenemeyen, sonra kalan modelin kontrol edilemeyen modları atılır; atma, değişmez alt uzayın dik tümleyenine izdüşümle. Kural round-5'teki 40 `minreal/ss` durumunun hepsinde MATLAB'ın derecesini veriyor (sabit 8–14 aralığında çalışıyor, 10 seçildi); tol = 1e-4 gibi büyük toleranslarda MATLAB yaklaşık indirgeme yapar, N4 burada C sonucunun özgün modele MATLAB'ınkinden uzak olmamasını arar.
- **Tanımlayıcı → açık biçim:** E'nin en küçük tekil değeri `100·n·eps·max(‖A‖F, ‖E‖F)` altındaysa tekil sayılır; Wong dizileri sonlu ve sonsuz alt uzayları verir, sonsuz kısım `D`'ye katılır; `Ci·N^k·Bi ≠ 0` (k ≥ 1) ise model uygun değildir.
