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
| 3 | C çalışma kütüphanesi: MATLAB değer türü (sınıf, boyut, karmaşıklık) ve listedeki fonksiyonlar; Linux'ta referansa karşı, sonra N4 | Sürüyor. Linux'ta 4151 vaka MATLAB ile aynı; 1230 vaka henüz yazılmamış bölümlerde (doğrusal cebir, polinom/interp, struct/hücre, metin, rastgele sayı); 5 fark (aşağıda) |
| 4 | Dönüştürücü: dil yapılarını kapsayan deneme fonksiyonları C'ye çevrilip MATLAB ile karşılaştırılır | |
| 5 | Örnek amaç ve kısıt fonksiyonları (benim yazdığım): MATLAB ile C'nin değerleri, sayısal türev tutarlılığı, süre, parfor | |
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
| 4 | doğrusal cebir | sırada |
| 5 | polinom/interp, struct/hücre, metin | sırada |
| — | rastgele sayılar (rng, rand, randn, randi, randperm, RandStream) | `ref_rasgele.mat` bekleniyor |

Bilinen farklar (MATLAB'ın davranışı modellenemedi; ileride küçük bir yoklama ile çözülecek):

- `prod(x,'omitnan')` ve `cumtrapz(x)`: x'te hem NaN hem Inf bulunan karmaşık uç durum (3 vaka).
- `char` birden çok girdiyle ve hücre girdisiyle (2 vaka; 5. partide).

Ölçülen kurallardan bazıları:

- Toplam ve çarpım ilk elemandan sırayla birikir; 1000 elemanlık vektörlerde bit bit aynı.
- Karmaşık sıralama: önce büyüklük, sonra açı. Artan sıralamada sanal kısmı -0 olan sayı +0 sayılır (-1-0i ile -1+0i eşit); azalan sıralamada açı olduğu gibi alınır. İki sonsuz büyüklükte reel kısım belirler.
- `sort`, `sortrows`, `unique` kararlıdır; NaN artan sıralamada sonda, azalanda başta. Küme fonksiyonlarında her NaN ayrı değerdir.
- `mode` NaN'ları ayrı değer sayar; sanal kısımları sıfır olan karmaşık girdiyi reel işler. `median(x,'all')` da öyle; boyutlu `median` karmaşık sırayı kullanır.
- `maxk`/`mink` NaN'ı her iki yönde sona koyar; `any` NaN parçası olan elemanı yok sayar.

