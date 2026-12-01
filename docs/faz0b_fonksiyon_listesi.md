# Faz0b — Fonksiyon listesi (sizin dolduracağınız şablon)

Amaç ve kısıt fonksiyonlarınızda kullandığınız fonksiyonları burada listeleyin. Kodunuzu paylaşmanız gerekmiyor; yalnızca fonksiyon adı, çağrı biçimi ve nesne tipleri yeterli. Değişken adlarını ve sayısal değerleri genel tutabilirsiniz (ör. `G`, `w`).

Bu dosyayı doldurmanın iki yolu var:
- GitHub'da `dev` dalında bu dosyayı açıp kalem simgesiyle (Edit) düzenleyin, sonra "Commit changes" deyin.
- Ya da tabloyu sohbete yapıştırın.

Örnek satırları (`örnek:` ile başlayanlar) silebilir ya da üzerine yazabilirsiniz.

## 1. Control System / Robust Control Toolbox fonksiyonları

| # | Fonksiyon | Çağrı biçimi | Girdi nesnesi | Zaman | Uygun olmayan girdi olabilir mi? | Kullandığınız çıktılar | Seçenek / tolerans | Frekans döngüsü içinde mi? | Not |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 'tunableGain' | 'K = tunableGain('k', gain1_numeric);' | 'double' | her ikisi | evet | 'K' | - | - | 'connect' ile kullanabilmek için input ve output isimleri eklenebilir.  |
| 2 | 'getLoopTransfer' |'L =  getLoopTransfer(T,{'inp1', 'inp2', 'inp3'}, -1);'| 'genss'|her ikisi|evet|'L'|-|-|-|
| 3 | 'getIOTransfer' |'H =  getIOTransfer(T,{'inp1', 'inp2', 'inp3'}, {'out1', 'out2', 'out3'});'| 'genss'|her ikisi|evet|'H'|-|-|-|
| 4 | `freqresp` | `H = freqresp(G, w)` | 'ss', 'tf', 'zpk', 'genss', 'dss' | her ikisi | evet | `H` | — | evet | `w` 200 veya daha fazla noktalı `logspace` veya tek nokta |
| 5 |'getBlockValue'| 'val = getBlockValue(M,blockname)'|'genss','uss' | - | evet |'val'|-|-| şimdilik sadece scaler nümerik değer döndürelim|
| 6 |'setBlockValue'| 'M = setBlockValue(M0,blockname,val)'|'genss','uss' | - | evet |'M'|-|-| modifiye edilmiş 'genss' nesnesi döndürülecek. |
| 7 |'getValue'| 'blk = setValue(blk0,val)'|'ss', 'tf', 'zpk', 'genss', 'dss' | - | evet |'blk'|-|-| blk0 girdi tipi val ile modifiye edilmiş hali ile çıktı olarak döndürülecek.|
| 8 | | | | | | | | | |
| 9 | | | | | | | | | |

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
(buraya yazın)
```

## 5. Yapı bilgileri (yaklaşık değerler yeterli)

| Soru | Yanıt |
|---|---|
| Tipik durum sayısı (`order`) — tesis, kontrolör, kapalı çevrim | |
| Frekans ızgarası nokta sayısı | |
| Bir amaç + kısıt değerlendirmesinde yaklaşık kaç toolbox çağrısı oluyor? | |
| Şu an bir değerlendirme MATLAB'da yaklaşık kaç saniye sürüyor? | |
| Amaç ve kısıt fonksiyonları ortak ara sonuçları nasıl paylaşıyor (ör. global, persistent, ayrı bir yardımcı fonksiyon)? | |
