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
| 2–3 | `getLoopTransfer`, `getIOTransfer` | döngü | Referans bekleniyor; analiz noktasının açılması (opening) C'ye eklenecek |
| 4 | `freqresp` | frekans | Verilen `w` ile hazır; otomatik ızgara ve `'Hz'` referans bekliyor |
| 5–6 | `getBlockValue`, `setBlockValue` | blok | Tek blok biçimi hazır; diğer biçimler (struct, çoklu ad, blok nesnesi) referans bekliyor |
| 7–8 | `getValue`, `setValue` | blok | `getValue(M)` hazır; `getValue(M, değerler)` ve `setValue` referans bekliyor |
| 9 | `pade` | ayrıklaştırma | Referans bekleniyor; **soru 1** |
| 10–12 | `tfdata`, `zpkdata`, `ssdata` | veri | **C/MEX yazıldı**, N4 bekliyor (`ssdata` tanımlayıcı modelde henüz yok) |
| 13 | `isempty` | sorgu | Faz0'da hazır |
| 14–15 | `isfinite`, `isreal` | sorgu | **Yazıldı**, N4 bekliyor |
| 16 | `istable` | sorgu | `isstable` olarak **yazıldı** (**soru 3**) |
| 17–18 | `order`, `size` | sorgu | Hazır (`[ny, nu] = size(sys)` dahil) |
| 19–20 | `permute`, `reshape` | — | **Soru 4** |
| 21–29 | `feedback`, `connect`, `sumblk`, `series`, `parallel`, `append`, `blkdiag`, `inv`, `lft` | bağlantı | Faz0'da hazır |
| 30 | `c2d` | ayrıklaştırma | **zoh, foh, impulse, tustin (ön bükmeli) yazıldı**; `matched` ve `genss` referans bekliyor |
| 31–32 | `d2c`, `d2d` | ayrıklaştırma | Referans bekleniyor (matris logaritması gerekiyor) |
| 33 | `prescale` | ölçekleme | Referans bekleniyor (MATLAB'ın algoritması ölçülecek) |
| 34–35 | `minreal`, `sminreal` | sadeleştirme | Faz0'da hazır |
| 36–37 | `step`, `stepinfo` | zaman | Referans bekleniyor; **soru 2** |
| 38 | `sigma` | frekans | Verilen `w` ile **yazıldı** (tip 0–3); otomatik ızgara **soru 2** |
| 39–40 | `evalfr`, `dcgain` | frekans | **Yazıldı** |
| 41 | `bandwidth` | frekans | Referans bekleniyor |
| 42 | `getPeakGain` | frekans | **Yazıldı** (tol, `[fmin fmax]` bandı, 2 çıktı); Bruinsma–Steinbuch + tepe cilalama |
| 43 | `getGainCrossover` | frekans | Referans bekleniyor; MIMO'da tüm tekil değer kesişimleri (Hamilton özdeğerleri) |
| 44 | `norm` | frekans | H2 ve `Inf` (`'inf'`, tol, `[ninf, fpeak]`) **yazıldı** |
| 45–46 | `db2mag`, `mag2db` | sayısal | **Yazıldı** |
| 47 | `pole` | kök | **Yazıldı** |
| 48–50 | `zero`, `damp`, `tzero` | kök | **Yazıldı**: `tzero` (2 çıktı, `(A,B,C,D[,E])` biçimi), `zero` (SISO'da kazanç), `damp` (3 çıktı) |
| 51–52 | `allmargin`, `margin` | frekans | Referans bekleniyor |
| 53–54 | `lqr`, `dlqr` | tasarım | **Yazıldı** (Riccati: sıralı Schur / QZ) |
| 55 | `gram` | tasarım | **Yazıldı** (`c`, `o`, `cf`, `of`) |
| 56–57 | `ctrb`, `obsv` | tasarım | **Yazıldı** |
| 58–65 | `isinf`, `isnan`, `any`, `all`, `min`, `max`, `svd`, `eig` | sayısal | Sayısal dizilerde Faz1 dönüştürücüsünün işi; `eig(sys)` referansla kontrol ediliyor |

"Yazıldı": C'de var, SciPy/NumPy'ye karşı birim testi geçti (`tests/py/test_analysis.py`, 1230 kontrol), MATLAB'a karşı N4 doğrulaması bekleniyor.

## Sorular

1. **`pade`:** Zaman gecikmeli model kullanıyor musunuz (`InputDelay`, `OutputDelay`, `IODelay` ya da `exp(-T*s)`)? Kullanıyorsanız gecikme özelliğini nesne kapsamına eklemem gerekir. Yoksa yalnızca `[num, den] = pade(T, N)` biçimi mi kullanılıyor?
2. **Otomatik ızgaralar:** `step`, `sigma` ve `freqresp`'e zaman/frekans vektörünü her zaman siz mi veriyorsunuz, yoksa MATLAB'ın kendi seçtiği ızgarayı da kullanıyor musunuz? MATLAB'ın otomatik ızgara kuralını birebir taklit etmek mümkün ama zahmetli; gerekmiyorsa atlarım.
3. **`istable`:** Listede `istable` yazıyor; `isstable` mi kastedildi? (`istable` MATLAB'da tablo türü sorgusudur.)
4. **`permute`, `reshape`:** Sayısal dizilerde mi (ör. `freqresp` çıktısı ny×nu×nw) kullanılıyor, yoksa model dizilerinde mi? Model dizileri şu an kapsam dışı.

## Algoritma notları

- **Lyapunov (`gram`, `norm(sys,2)`):** Bartels–Stewart; sürekli için LAPACK `dtrsyl`, ayrık için Schur biçiminde blok geri yerine koyma. Cholesky çarpanı üst üçgen R, W = R'R.
- **Riccati (`lqr`, `dlqr`):** Sürekli: Hamilton matrisinin kararlı Schur alt uzayı (`dgees` + `dtrsen`). Ayrık: simplektik demetin birim çember içindeki öz alt uzayı (`dgges` + `dtgsen`). Kararlı çözüm yoksa hata.
- **`expm`:** Ölçekleme ve kareleme, Padé 3/5/7/9/13 (Higham 2005).
- **`c2d`:** zoh/foh/impulse genişletilmiş matrisin üsteli ile; tustin (ön bükmeli) kapalı formülle. Sonuç sınıfı girdinin sınıfıdır.
- **`tzero`:** Emami-Naeini & Van Dooren indirgemesi (SVD ile rank kararları), ardından ikili sistemde aynısı; kalan kare demetin sonlu genelleştirilmiş özdeğerleri. Normal rank ikinci çıktıdır.
- **`norm(sys, Inf)`, `getPeakGain`:** Bruinsma–Steinbuch (Hamilton matrisinin sanal eksen özdeğerleri), sonra altın oran aramasıyla tepe frekansında cilalama; ayrık modeller çift doğrusal dönüşümle. Kararsız modelde MATLAB gibi L∞ normu; kararlılık sınırındaki kutupta `Inf`. MATLAB sonucu yalnızca kendi toleransı (%1) kadar doğru olduğundan N4 bu fonksiyonlarda %1'e kadar farkı ayrıca bildirir.
