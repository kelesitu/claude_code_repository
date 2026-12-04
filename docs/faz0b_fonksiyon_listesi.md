# Faz0b — Fonksiyon listesi (sizin dolduracağınız şablon)

Amaç ve kısıt fonksiyonlarınızda kullandığınız fonksiyonları burada listeleyin. Kodunuzu paylaşmanız gerekmiyor; yalnızca fonksiyon adı, çağrı biçimi ve nesne tipleri yeterli. Değişken adlarını ve sayısal değerleri genel tutabilirsiniz (ör. `G`, `w`).

Bu dosyayı doldurmanın iki yolu var:
- GitHub'da `dev` dalında bu dosyayı açıp kalem simgesiyle (Edit) düzenleyin, sonra "Commit changes" deyin.
- Ya da tabloyu sohbete yapıştırın.

Örnek satırları (`örnek:` ile başlayanlar) silebilir ya da üzerine yazabilirsiniz.

## 1. Control System / Robust Control Toolbox fonksiyonları

| # | Fonksiyon | Çağrı biçimi | Girdi nesnesi | Zaman | Uygun olmayan girdi olabilir mi? | Kullandığınız çıktılar | Seçenek / tolerans | Frekans döngüsü içinde mi? | Not |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 'tunableGain' | |  |  |  |  | - | - | 'connect' ile kullanabilmek için input ve output isimleri eklenebilir.  |
| 2 | 'getLoopTransfer' || ||||-|-|-|
| 3 | 'getIOTransfer' || ||||-|-|-|
| 4 | `freqresp` | |  |  |  |  | — |  | `w` 200 veya daha fazla noktalı `logspace` veya tek nokta |
| 5 |'getBlockValue'| | | - |  ||-|-| |
| 6 |'setBlockValue'| | | - |  ||-|-|  |
| 7 |'getValue'| | | - |  ||-|-| |
| 8 |'setValue' | | | | | | | | |
| 9 | 'pade'| | | | | | | | |
| 10 | 'tfdata'| | | | | | | | |
| 11 | 'zpkdata'| | | | | | | | |
| 12 | 'ssdata'| | | | | | | | |
| 13 | 'isempty'| | | | | | | | |
| 14 | 'isfinite'| | | | | | | | |
| 15 | 'isreal'| | | | | | | | |
| 16 | 'isstable'| | | | | | | | |
| 17 | 'order'| | | | | | | | |
| 18 | 'size'| | | | | | | | |
| 19 | 'permute'| | | | | | | | |
| 20 | 'reshape'| | | | | | | | |
| 21 | 'feedback'| | | | | | | | |
| 22 | 'connect'| | | | | | | | |
| 23 | 'sumblk'| | | | | | | | |
| 24 | 'series'| | | | | | | | |
| 25 | 'parallel'| | | | | | | | |
| 26 | 'append'| | | | | | | | |
| 27 | 'blkdiag'| | | | | | | | |
| 28 | 'inv'| | | | | | | | |
| 29 | 'lft'| | | | | | | | |
| 30 | 'c2d'| | | | | | | | |
| 31 | 'd2c'| | | | | | | | |
| 32 | 'd2d'| | | | | | | | |
| 33 | 'prescale'| | | | | | | | Bildiğim kadarı ile bazı fonksiyonların içinde otomatik olarak prescale kullanılıyor |
| 34 | 'minreal'| | | | | | | | |
| 35 | 'sminreal'| | | | | | | | |
| 36 | 'step'| | | | | | | | |
| 37 | 'stepinfo'| | | | | | | | |
| 38 | 'sigma'| | | | | | | | Plot özellikleri dışındaki kullanım|
| 39 | 'evalfr'| | | | | | | | |
| 40 | 'dcgain'| | | | | | | | |
| 41 | 'bandwidth'| | | | | | | | |
| 42 | 'getPeakGain'| | | | | | | | |
| 43 | 'getGainCrossover'| | | | | | | | Mimo sistemler için bütün sv kesişim değerlerinin listelemesi olsun(haeig). |
| 44 | 'norm'| | | | | | | | |
| 45 | 'db2mag'| | | | | | | | |
| 46 | 'mag2db'| | | | | | | | |
| 47 | 'pole'| | | | | | | | |
| 48 | 'zero'| | | | | | | | |
| 49 | 'damp'| | | | | | | | |
| 50 | 'tzero'| | | | | | | | |
| 51 | 'allmargin'| | | | | | | | |
| 52 | 'margin'| | | | | | | | |
| 53 | 'lqr'| | | | | | | | |
| 54 | 'dlqr'| | | | | | | | |
| 55 | 'gram'| | | | | | | | |
| 56 | 'ctrb'| | | | | | | | |
| 57 | 'obsv'| | | | | | | | |
| 58 | 'isinf'| | | | | | | | |
| 59 | 'isnan'| | | | | | | | |
| 60 | 'any'| | | | | | | | |
| 61 | 'all'| | | | | | | | |
| 62 | 'min'| | | | | | | | |
| 63 | 'max'| | | | | | | | |
| 64 | 'svd'| | | | | | | | |
| 65 | 'eig'| | | | | | | | |
| 66 | 'loopsens'| | | | | | | | |
| 67 | 'mussv'| | | | | | | | Slicot kütüphanesinde üst mu sınırı hesaplanıyor sanırım|
| 68 | 'mussvextract'| | | | | | | | |
| 69 | 'diskmargin'| | | | | | | | mussv hesabından sonra bu fonksiyon daha basit hazırlanır.|
| 70 | 'robstab'| | | | | | | | mussv hesabından sonra bu fonksiyon daha basit hazırlanır.|



**Sütunların anlamı:**
- **Girdi nesnesi:** `ss`, `dss`, `tf`, `zpk`, `genss`, `uss` ya da sayısal matris.
- **Zaman:** sürekli, ayrık ya da her ikisi.
- **Kullandığınız çıktılar:** Fonksiyon birden fazla çıktı veriyorsa hangilerini kullandığınız. Örneğin `bode` için yalnızca genlik.
- **Seçenek / tolerans:** Fonksiyona verdiğiniz ek argümanlar. Örneğin `hinfnorm(T, 1e-6)`, `norm(T, inf)`, `sigma(G, w)`, `margin` çıktıları.
- **Frekans döngüsü içinde mi?** Fonksiyon `for k = 1:numel(w)` gibi bir döngünün içinde, tek frekansta mı çağrılıyor?

## 2. Belirsizlik (`ultidyn`) ile kullandığınız analizler

`ultidyn` kullandığınız için bu bölüm özellikle önemli: bu fonksiyonların SLICOT karşılığı yok, kendimiz yazacağız. Hangilerini kullandığınızı işaretleyin:

| Fonksiyon | Kullanıyor musunuz? | Çağrı biçimi / seçenekler |
|---|---|---|
| `usample` | | |
| `usubs` | | |
| `lftdata` | | |
| `robstab` | | |
| `wcgain` | | |
| `wcsens`, `wcmargin` | | |
| `mussv` | | |
| `robuststab`, `robustperf` (eski adlar) | | |
| Diğer: | | |

## 3. `AnalysisPoint` ile kullandığınız sorgular

| Fonksiyon | Kullanıyor musunuz? | Çağrı biçimi |
|---|---|---|
| `getLoopTransfer` | | |
| `getIOTransfer` | | |
| `getSensitivity` | | |
| `getCompSensitivity` | | |
| Diğer: | | |

## 4. Genel MATLAB fonksiyonları

Dönüştürücü (Faz1) bunları da C'ye çevirecek. Kullandıklarınızı yazmanız yeterli; örnek liste: `eig`, `svd`, `norm`, `max`, `min`, `abs`, `angle`, `unwrap`, `log10`, `sqrt`, `exp`, `real`, `imag`, `sort`, `find`, `any`, `all`, `logspace`, `linspace`, `interp1`, `trapz`, `cumsum`, `isnan`, `isinf`.

Kullandıklarınız:

```
eig, svd, norm, max, min, abs, angle, unwrap, log10, sqrt, exp, real, imag, sort, find, any, all, logspace, linspace, interp1, trapz, cumsum, isnan, isinf, linspace
```

## 5. Yapı bilgileri (yaklaşık değerler yeterli)

| Soru | Yanıt |
|---|---|
| Tipik durum sayısı (`order`) — tesis, kontrolör, kapalı çevrim | |
| Frekans ızgarası nokta sayısı | |
| Bir amaç + kısıt değerlendirmesinde yaklaşık kaç toolbox çağrısı oluyor? | |
| Şu an bir değerlendirme MATLAB'da yaklaşık kaç saniye sürüyor? | |
| Amaç ve kısıt fonksiyonları ortak ara sonuçları nasıl paylaşıyor (ör. global, persistent, ayrı bir yardımcı fonksiyon)? | |
