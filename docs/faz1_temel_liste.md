# Faz1 — MATLAB temel fonksiyonları ve dil yapıları: kapsam listesi

Bu liste, C çalışma kütüphanesinin ve dönüştürücünün destekleyeceği MATLAB parçalarını tanımlar. Listedeki her parça önce MATLAB'da ölçülür (`ip_ref_run('temel')`), sonra C'de yazılıp MEX üzerinden MATLAB ile karşılaştırılır (N4). Control/Robust fonksiyonları Faz0b'de bitti ([liste](faz0b_fonksiyon_listesi.md)); burada yalnızca MATLAB'ın kendisi var.

Bu dosyayı GitHub'da düzenleyerek ya da sohbete yazarak:
- eksik gördüğünüz fonksiyonu ekleyebilirsiniz;
- kullanmadığınız bir şeyi "gerek yok" diye işaretleyebilirsiniz;
- 4. bölümdeki "kapsam dışı" önerilerinden kullandıklarınızı söyleyebilirsiniz.

## 1. Doğruluk ölçütü

| Sonuç türü | C'den beklenen |
|---|---|
| Sınıf, boyut, gerçel/karmaşık bayrağı | MATLAB'ınkiyle tam aynı (ör. `sqrt(-1)` karmaşık, `isnan` mantıksal, `sum(zeros(0,3))` 1×3) |
| Eleman eleman fonksiyonlar (`exp`, `sin`, ...) | En çok 1–2 ulp fark (MSVC'nin matematik kütüphanesi MATLAB'ınkinden son bitte ayrılabilir) |
| Toplama/indirgeme (`sum`, `mean`, `trapz`, ...) | Toplama sırasından gelen yuvarlama kadar |
| Lineer cebir (`eig`, `svd`, `\`, `inv`, ...) | C, MATLAB'ın kendi LAPACK/BLAS'ını (`libmwlapack`, MKL) çağırır; aynı rutin ve aynı ön işlemle sonuç büyük çoğunlukla bit düzeyinde aynı. Özvektör/tekil vektörlerin işaret ve ölçek kuralı MATLAB'ınki |
| Tam sayı sonuçlar (indisler, `find`, `sort`'un sırası, `unique`, mantıksal sonuçlar) | Tam aynı. Yalnızca yuvarlama gürültüsünün belirlediği eşitliklerde ayrılabilir; N4 bunları ayrıca gösterir |
| Hata durumları | Aynı hata kimliği (boyut uyumsuzluğu, sınır dışı indis, ...); uyarılar (`MATLAB:singularMatrix`, ...) aynı koşulda |

## 2. Veri türleri

| Tür | Kapsam |
|---|---|
| `double` gerçel ve karmaşık, her boyutta (boş, skaler, vektör, matris, N-B) | Evet |
| `logical` | Evet |
| `char` (sinyal adları, seçenekler, `sprintf`) | Evet |
| `struct` (skaler ve struct dizisi, iç içe) | Evet |
| `cell` (ad listeleri, `varargin`, `cellfun`) | Evet |
| Fonksiyon tutamacı ve anonim fonksiyon (yakalanan değerlerle) | Evet |
| Control/Robust nesneleri (`ss`, `tf`, `zpk`, `genss`, `uss`, bloklar, `frd`) | Evet (Faz0b çekirdeği) |
| `single`, `int8`…`uint64`, `string` (`"..."`), `sparse`, `table`, `containers.Map`, `classdef` | Önerim: kapsam dışı (4. bölüm) |

## 3. Dil yapıları

| Grup | Desteklenecekler |
|---|---|
| İşleçler | `+ - .* ./ .\ .^ * / \ ^ ' .'`, tekli `- + ~`, `== ~= < <= > >=`, `& | ~ xor`, `&& ||` (kısa devre), `a:b`, `a:s:b`; örtük genişletme (R2016b+); karmaşıkta `<`/`>` gerçel kısımla |
| Matris kurma | `[a b; c d]`, boş elemanlar (`[zeros(1,0) 5]`), `{...}`, karışık sınıflarda MATLAB'ın sınıf kuralı (`[true 2]` → double, `['a' 66]` → char) |
| İndisleme | Doğrusal, alt indis, mantıksal, `end`, `:`, aralıklar; `A(:)`; skaler genişletmeli atama; büyüyerek atama (`x(end+1) = ...`, `s(k).a = ...`); silme (`x(i) = []`, `A(:,k) = []`); `c{i}`, `c(i)`, `c{:}` virgül listesi; `s.a`, `s.(ad)`, `s(i).a`, iç içe `s.a.b(k)` |
| Akış | `if/elseif/else`, `for` (aralık, vektör, matris sütunları, hücre), `while`, `break`, `continue`, `return`, `switch` (sayı, metin, `case {..}`), `try/catch` (`err.identifier`, `err.message`) |
| Fonksiyonlar | Ana, yerel ve iç içe fonksiyonlar; birden çok çıktı; `~` ile atlanan çıktı; `varargin`/`varargout`, `nargin`/`nargout`, `narginchk`/`nargoutchk`; anonim fonksiyonlar ve tutamaçlar; `feval` |
| Hata ve uyarı | `error(id, biçim, ...)`, `error(struct)`, `warning(...)`, `assert`, `rethrow`, `MException` (temel kullanım) |
| Çıktı | `disp`, `fprintf`, `;` konmamış satırlar: MATLAB'daki gibi ekrana yazar (önerim; isterseniz sessiz) |

## 4. Fonksiyonlar

Her satırdaki "biçimler" MATLAB R2019b'nin kabul ettiği çağrılardır; ölçüm bunların hepsini boş, skaler, satır/sütun, matris, 3-B, `NaN`/`Inf`/`-0`, karmaşık (sanal kısmı 0 olan dahil), `logical` ve `char` girdilerle dener.

### 4.1 Oluşturma ve boyut (`elmat`)

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `zeros`, `ones`, `eye`, `NaN`, `Inf` | `(n)`, `(m,n)`, `(m,n,p)`, `([m n])`, negatif boyut → 0, `'like'` |
| `true`, `false` | aynı boyut biçimleri |
| `pi`, `eps`, `realmax`, `realmin`, `i`/`j`, `1i` | `eps(x)` dahil |
| `linspace`, `logspace` | `n` = 0, 1, 2; `logspace(a, pi)`; ters sıralı uçlar |
| `colon` | `a:b`, `a:s:b`, kesirli adım, boş aralık, negatif adım |
| `size`, `length`, `numel`, `ndims` | `[m,n] = size(3-B)`, `size(x,dim)`, `size(x,[1 2])` (R2019b) |
| `isempty`, `isscalar`, `isvector`, `isrow`, `iscolumn`, `ismatrix` | 0×0, 1×0, 0×3, 3-B |
| `repmat`, `reshape`, `cat`, `horzcat`, `vertcat` | `reshape(x,[],n)`; boşların birleştirilmesi; uyumsuz boyut hatası |
| `permute`, `ipermute`, `squeeze` | `freqresp` çıktısı gibi 3-B diziler |
| `fliplr`, `flipud`, `flip`, `rot90`, `circshift` | `dim` ve `k` biçimleri |
| `diag`, `tril`, `triu`, `blkdiag`, `kron` | `diag(v,k)`, `diag(A,k)`, dikdörtgen matris |
| `meshgrid`, `ndgrid` | 2 ve 3 girdi |
| `find` | `find(x,k)`, `'first'`/`'last'`, `[r,c]`, `[r,c,v]`, satır/sütun yönü |
| `sub2ind`, `ind2sub`, `nnz` | sınır dışı hata |
| `isequal`, `isequaln` | farklı sınıflar, `NaN`, farklı boyut |
| `accumarray` | temel biçim (indis, değer, boyut) |

### 4.2 Temel matematik (`elfun`, `specfun`)

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `abs`, `sign`, `sqrt`, `nthroot`, `realsqrt` | negatif girdide karmaşığa geçiş (`sqrt`), `nthroot(-8,3) = -2` |
| `exp`, `expm1`, `log`, `log1p`, `log2`, `log10`, `pow2`, `nextpow2`, `reallog` | `[f,e] = log2(x)`; negatif/sıfır girdi |
| `sin`, `cos`, `tan`, `sec`, `csc`, `cot`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` | tanım aralığı dışı (`asin(2)` karmaşık) |
| `sind`, `cosd`, `tand`, `asind`, `acosd`, `atand`, `deg2rad`, `rad2deg` | tam açılarda kesin değer (`sind(180) = 0`) |
| `hypot`, `power`, `mod`, `rem` | negatif ve sıfır bölen, `Inf` |
| `real`, `imag`, `conj`, `angle`, `complex`, `isreal`, `cplxpair` | `complex(1,0)` (karmaşık bayrağı), `cplxpair` toleransı |
| `unwrap` | `tol` ve `dim` |
| `round`, `fix`, `floor`, `ceil` | `round(x, n)`, `.5` durumları, karmaşık |
| `gcd`, `lcm`, `factorial`, `nchoosek`, `gamma` | |
| `cross`, `dot` | `dim` biçimi |

### 4.3 Lineer cebir (`matfun`)

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `mtimes`, `mldivide` (`\`), `mrdivide` (`/`) | boş boyutlar (3×0 · 0×4), üçgen/simetrik pozitif tanımlı/genel kare, tekil (uyarı + `Inf`/`NaN`), dikdörtgen (en küçük kareler, rank eksik), karmaşık |
| `mpower` (`^`) | tam sayı, negatif tam sayı, kesirli üs, `skaler^matris` |
| `inv`, `det`, `pinv`, `rank`, `trace`, `cond`, `rcond`, `null`, `orth` | tekil ve neredeyse tekil; `pinv(A,tol)`, `rank(A,tol)` |
| `norm`, `vecnorm` | vektör: 1, 2, `Inf`, `-Inf`, p, `'fro'`; matris: 1, 2, `Inf`, `'fro'`; boş |
| `eig` | `eig(A)`, `[V,D]`, `[V,D,W]`, `eig(A,B)`, `'vector'`/`'matrix'`, `'nobalance'`; simetrik (artan sıra) ve genel; karmaşık |
| `svd` | `s`, `[U,S,V]`, `'econ'`, `0` |
| `qr`, `lu`, `chol` | `qr(A,0)`, `[Q,R,E]`, `[L,U,P]`, `'vector'`, `[R,p] = chol(A)`, `'lower'` |
| `schur`, `hess`, `balance` | `'real'`/`'complex'`, `[T,B] = balance(A)` |
| `expm`, `logm`, `sqrtm` | |
| `linsolve` | seçenek yapısıyla (`UT`, `LT`, `SYM`, `POSDEF`) |

### 4.4 Veri işleme (`datafun`)

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `max`, `min` | `(x)`, `(x,[],dim)`, `(x,y)`, `[m,i]`, `'all'`, `'omitnan'`/`'includenan'`; karmaşıkta önce mutlak değer sonra açı; eşitlikte ilk indis |
| `sum`, `prod`, `cumsum`, `cumprod` | `dim`, `'all'`, `'omitnan'`, `'double'`/`'native'`, `'reverse'`; boş girdilerin sonucu |
| `mean`, `median`, `mode`, `std`, `var` | `dim`, ağırlık `w` (0/1), `'omitnan'` |
| `sort`, `sortrows`, `issorted` | `'ascend'`/`'descend'`, `dim`, `[s,i]` (eşitlikte kararlı), `NaN`'ın yeri, karmaşık sıralama; `sortrows(A, [2 -1])` |
| `cummax`, `cummin`, `bounds`, `maxk`, `mink` | |
| `diff`, `trapz`, `cumtrapz` | `diff(x,n,dim)`, `trapz(x,y)`, `trapz(y,dim)` |
| `any`, `all`, `xor`, `and`, `or`, `not` | `dim`, `'all'`, boş girdi |
| `unique`, `ismember`, `intersect`, `union`, `setdiff` | `'stable'`/`'sorted'`, `'rows'`, 3 çıktı, `NaN` |

### 4.5 Polinom ve aradeğerleme (`polyfun`)

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `polyval`, `polyfit`, `roots`, `poly` | baştaki/sondaki sıfırlar, matris girdisi (`poly(A)`), `polyfit` 1 çıktı |
| `conv`, `deconv`, `polyder`, `polyint`, `residue` | `conv(a,b,'same')`, `[q,r] = deconv`, `polyder(a,b)` |
| `interp1` | `'linear'`, `'nearest'`, `'next'`, `'previous'`, `'pchip'`, `'cubic'`, `'spline'`, `'makima'`; `'extrap'` ve dış değer; matris `y`; satır/sütun yönü; tekrarlı/azalan `x` |
| `interp2` | `'linear'`, `'nearest'`, `'cubic'`, `'spline'` (önerim: yalnızca kullanıyorsanız) |
| `spline`, `pchip`, `ppval` | |

### 4.6 Tür, yapı ve hücre

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `double`, `logical`, `char`, `class`, `isa`, `cast` | `logical(NaN)` hatası, `isa(x,'numeric')`/`'float'` |
| `isnumeric`, `islogical`, `ischar`, `iscell`, `isstruct`, `iscellstr`, `isfloat`, `isfield`, `isnan`, `isinf`, `isfinite` | |
| `struct`, `fieldnames`, `rmfield`, `setfield`, `getfield`, `orderfields`, `struct2cell`, `cell2struct` | `struct('a', {1,2})` → struct dizisi, `struct('a', {{..}})` |
| `cell`, `num2cell`, `cell2mat`, `deal` | |
| `cellfun`, `arrayfun`, `structfun` | `'UniformOutput', false`, birden çok çıktı, `cellfun('isempty', c)` biçimi |

### 4.7 Metin (sinyal adları ve iletiler için)

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `sprintf`, `num2str`, `int2str`, `mat2str` | `%d %i %g %f %e %s %c %%`, genişlik/duyarlık, vektörün biçimi tekrar kullanması, `num2str(x, n)` |
| `strcat`, `strcmp`, `strcmpi`, `strncmp`, `strncmpi` | hücre ile metin; `strcat`'in sondaki boşlukları silmesi |
| `upper`, `lower`, `strtrim`, `strrep`, `strsplit`, `strjoin`, `strfind` | |
| `contains`, `startsWith`, `endsWith`, `str2double`, `num2cell` | char ve hücre girdisi |
| `regexp`, `regexprep` | önerim: yalnızca kullanıyorsanız |

### 4.8 Rastgele sayılar

Amaç: aynı tohumdan MATLAB'la bit düzeyinde aynı sayı dizisi. Ölçüm: `ip_ref_run('rasgele')`.

| Fonksiyon | Biçimler / ölçülecekler |
|---|---|
| `rng` | `rng(tohum)`, `rng(tohum, tip)`, `rng('default')`, `s = rng; ...; rng(s)`, `rng('shuffle')` (saatten tohum; MATLAB'la karşılaştırılamaz). Tipler: `'twister'` (varsayılan), `'simdTwister'`, `'combRecursive'`, `'multFibonacci'`, `'philox'`, `'threefry'`, `'v4'`, `'v5uniform'`, `'v5normal'` |
| `rand`, `randn` | boyut biçimleri, `'like'` (karmaşık), ardışık çağrıların akışı nasıl tükettiği; `randn`'in normal dönüşümleri (`Ziggurat`, `Polar`, `Inversion`) |
| `randi` | `randi(imax, ...)`, `randi([imin imax], ...)`, büyük aralıklar (2^32 üstü, 2^53'e kadar) |
| `randperm` | `randperm(n)`, `randperm(n, k)` |
| `RandStream` | `RandStream(tip, 'Seed', s, 'NormalTransform', ...)`, `FullPrecision`, `Antithetic`, `Substream`, `RandStream.create(..., 'NumStreams', 'StreamIndices')`, `rand(s, ...)`; eski sözdizimi `rand('twister', s)` |

### 4.9 Diğer

| Fonksiyon | Önerilen davranış |
|---|---|
| `tic`, `toc` | Çalışır (C'de saat) |
| `isempty`, `exist` | `exist` yalnızca değişken için (`exist('x','var')`) |
| `validateattributes`, `inputParser` | Önerim: kapsam dışı; kullanıyorsanız söyleyin |
| `fzero`, `fminbnd`, `fminsearch` | Önerim: kapsam dışı; amaç fonksiyonu içinde kullanıyorsanız söyleyin |

## 5. Kapsam dışı önerileri

Aşağıdakileri kullanıyorsanız söyleyin, listeye ekleyelim:

- `single` ve tam sayı türleri (`int32` ...), `string` (`"..."`), `sparse`, `table`, `containers.Map`, `classdef`.
- `global` ve `persistent`. Sizin cevabınıza göre kullanılmıyor.
- `eval`, `evalin`, `assignin`, `load`/`save` ve dosya işlemleri, grafik (`plot`, `figure`, ...).

## 6. Doğrulama sırası

1. **Referans (sizin makinenizde):** `ip_ref_run('temel')` ve `ip_ref_run('rasgele')` bu listedeki her biçimi ve kenar durumunu MATLAB'da çalıştırıp sonuçları kaydeder.
2. **C çalışma kütüphanesi:** listedeki fonksiyonlar C'de, MATLAB değerleriyle aynı türde (sınıf, boyut, karmaşıklık) çalışır. Linux'ta referansa karşı sınanır.
3. **N4 (sizin makinenizde):** aynı vakalar MEX üzerinden MATLAB ile karşılaştırılır, parfor bit testiyle birlikte.
4. **Dönüştürücü:** dil yapılarını kapsayan deneme fonksiyonları (benim yazdığım) C'ye çevrilir, MATLAB ile karşılaştırılır.
5. **Örnek amaç ve kısıt fonksiyonları:** Control/Robust ve temel fonksiyonlarla benim yazdığım fonksiyonlar. Farklı durum sayıları, 100–1000 noktalı frekans ızgaraları, ortak ve ortak olmayan hesaplar. Birkaç x'te MATLAB ile C'nin değerleri, sayısal türev tutarlılığı, süre ve parfor.
6. **Son denetim (önerim):** kendi kodunuz hazır olduğunda `ip_envanter` raporu, listede eksik kalan bir şey olup olmadığını gösterir. Kod paylaşılmaz; yalnızca rapor.
