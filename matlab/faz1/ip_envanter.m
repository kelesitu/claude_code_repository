function R = ip_envanter(girdi, varargin)
%IP_ENVANTER  Inventory of the MATLAB code of the objective/constraint
%   functions (Faz1). The report holds only MATLAB language constructs,
%   the names of MATLAB/toolbox functions with their call forms, option
%   words and line numbers. User identifiers are never written: files are
%   D01, D02, ..., user functions K01, K02, ..., names that MATLAB cannot
%   resolve B01, ...; variable and field names, texts and numbers do not
%   appear (see ipc_kelime for the option words that do).
%
%   R = ip_envanter(girdi)
%     girdi: a file name or path, a function name, a function handle, or
%     a cell of them, e.g. {'amac', 'kisit'} or {@amac, @kisit}. User
%     functions they call (resolved by MATLAB's which, outside matlabroot
%     and this repository) are followed and scanned too.
%   R = ip_envanter(girdi, 'Calistir', {@() amac(x0), @() kisit(x0)})
%     also runs each handle: its time (median of 'Tekrar' runs, default
%     3) and one run under the profiler (profile -detail builtin): the
%     MATLAB/toolbox functions actually called from user code, with call
%     counts and times (overloaded methods resolved at run time).
%   Other options: 'Rapor' (report path, default matlab/faz1/out/
%   envanter.txt), 'Eslesme' (the D/K/B -> name file, default
%   ip_envanter_dosyalar.txt next to the first input file, outside this
%   repository so that it is not uploaded by mistake).
%
%   Classification is MATLAB's own: a name is a variable when the function
%   assigns it (the rule MATLAB applies), otherwise a call resolved by
%   which(name, 'in', file); built-in, MATLAB, Control, Robust, other
%   toolbox, this repository (ctrl) or user. Cross-checks: getcallinfo
%   (MATLAB's call list) against the scanner's calls, and checkcode.
%
%   Files written: envanter.txt and envanter.mat (upload these) and the
%   D/K/B -> name file (stays with you).

o = struct('Calistir', {{}}, 'Rapor', '', 'Tekrar', 3, 'Cozucu', [], 'Eslesme', '');
for i = 1:2:numel(varargin)
    f = fieldnames(o);
    j = find(strcmpi(f, varargin{i}));
    if isempty(j)
        error('ip_envanter:arg', 'bilinmeyen secenek: %s', varargin{i});
    end
    o.(f{j}) = varargin{i + 1};
end
here = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(here));
if isempty(o.Rapor)
    o.Rapor = fullfile(here, 'out', 'envanter.txt');
end
outdir = fileparts(o.Rapor);
if ~isempty(outdir) && ~exist(outdir, 'dir')
    mkdir(outdir);
end
if isempty(o.Cozucu)
    o.Cozucu = @(name, file) cozucu_matlab(name, file, repo);
end
if ~iscell(girdi)
    girdi = {girdi};
end
if ~iscell(o.Calistir)
    o.Calistir = {o.Calistir};
end

% ------------------------------------------------------------ scanning
kuyruk = {};
for i = 1:numel(girdi)
    kuyruk{end + 1} = girisdosya(girdi{i}, i); %#ok<AGROW>
end
D = struct('id', {}, 'yol', {}, 'satir', {}, 'kod', {}, 'hata', {}, 'A', {}, 'cc', {}, 'gci', {});
cache = containers.Map();
kmap = containers.Map();     % user function path -> K id
bmap = containers.Map();     % unresolved name -> B id
taranan = {};
while ~isempty(kuyruk)
    yol = kuyruk{1};
    kuyruk(1) = [];
    if any(strcmpi(taranan, yol))
        continue;
    end
    taranan{end + 1} = yol; %#ok<AGROW>
    d = struct('id', sprintf('D%02d', numel(D) + 1), 'yol', yol, 'satir', 0, 'kod', 0, ...
        'hata', '', 'A', [], 'cc', [], 'gci', []);
    try
        P = ipc_parse(fileread(yol));
        d.satir = P.nlines;
        d.kod = P.ncode;
        d.A = ipc_scope(P);
    catch err
        if strncmp(err.identifier, 'ipc:', 4)
            d.hata = err.message;        % ipc messages hold no identifiers
        else
            st = err.stack(1);
            [~, sn] = fileparts(st.file);
            d.hata = sprintf('ic hata %s (%s satir %d)', err.identifier, sn, st.line);
        end
    end
    d.cc = cc_ids(yol);
    if ~isempty(d.A)
        % resolve the calls
        ev = d.A.ev;
        for k = find(strcmp({ev.t}, 'cagri'))
            name = ev(k).s;
            if any(strcmp(name, d.A.local))
                continue;
            end
            key = [name, '|', fileparts(yol)];
            if ~isKey(cache, key)
                r = struct('grp', '', 'kat', '', 'yol', '', 'ek', {{}});
                [r.grp, r.kat, r.yol, r.ek] = o.Cozucu(name, yol);
                cache(key) = r;
            end
            r = cache(key);
            if strcmp(r.grp, 'kullanici') && ~isempty(r.yol) && ...
                    ~isempty(regexp(r.yol, '\.m$', 'once')) && ~any(strcmpi(taranan, r.yol))
                kuyruk{end + 1} = r.yol; %#ok<AGROW>
            end
        end
        d.gci = gci_kiyas(yol, d.A);
        d.gci = gci_temizle(d.gci, d.A, yol, cache, o.Cozucu);
    end
    D(end + 1) = d; %#ok<AGROW>
end

% ---------------------------------------------------------- aggregation
ops = ctrl_islemleri(repo);
liste = kullanici_listesi(repo);
F = containers.Map();        % shown name -> struct
Y = containers.Map();        % construct -> refs
OP = containers.Map();
AL = containers.Map();
B = {};
for i = 1:numel(D)
    if isempty(D(i).A)
        continue;
    end
    ev = D(i).A.ev;
    for k = 1:numel(ev)
        e = ev(k);
        ref = sprintf('%s:%d', D(i).id, e.ln);
        switch e.t
            case 'cagri'
                if any(strcmp(e.s, D(i).A.local))
                    Y = addref(Y, 'cagri: yerel/ic ice fonksiyon', ref);
                    continue;
                end
                r = cache([e.s, '|', fileparts(D(i).yol)]);
                switch r.grp
                    case 'kullanici'
                        if ~isKey(kmap, lower(r.yol))
                            kmap(lower(r.yol)) = sprintf('K%02d', kmap.Count + 1);
                        end
                        if ~isempty(regexpi(r.yol, '\.mex\w*$', 'once'))
                            Y = addref(Y, 'cagri: kullanici MEX dosyasi', ref);
                        elseif ~isempty(regexpi(r.yol, '\.p$', 'once'))
                            Y = addref(Y, 'cagri: kullanici p-kodu', ref);
                        else
                            Y = addref(Y, 'cagri: kullanici fonksiyonu', ref);
                        end
                        continue;
                    case 'bulunamadi'
                        if ~isKey(bmap, e.s)
                            bmap(e.s) = sprintf('B%02d', bmap.Count + 1);
                        end
                        B{end + 1} = sprintf('%s %s (%s)', bmap(e.s), ref, e.how); %#ok<AGROW>
                        continue;
                end
                name = e.s;
                if isKey(F, name)
                    x = F(name);
                else
                    x = struct('ad', name, 'grp', r.grp, 'kat', r.kat, 'ek', {r.ek}, ...
                        'n', 0, 'refs', {{}}, 'bicim', {{}}, 'ctrl', any(strcmp(name, ops)), ...
                        'liste', any(strcmp(name, liste)));
                end
                x.n = x.n + 1;
                x.refs{end + 1} = ref;
                x.bicim{end + 1} = bicim(e);
                F(name) = x;
            case 'yapi'
                Y = addref(Y, e.s, ref);
            case 'op'
                OP = addref(OP, e.s, ref);
            case 'alan'
                if ipc_kelime(e.s)
                    AL = addref(AL, sprintf('.%s (%s)', e.s, e.how), ref);
                else
                    AL = addref(AL, sprintf('<alan> (%s)', e.how), ref);
                end
        end
    end
end

% ------------------------------------------------------------ run/profile
PR = struct('sure', [], 'tablo', [], 'kendi', NaN, 'toplam', NaN, 'hata', '');
if ~isempty(o.Calistir)
    PR = calistir(o.Calistir, o.Tekrar, taranan, repo);
end

% ------------------------------------------------------------ outputs
R = struct();
R.tarih = datestr(now, 'yyyy-mm-dd HH:MM');
R.matlab = version;
R.dosyalar = rmfield(D, {'yol', 'A'});
for i = 1:numel(R.dosyalar)
    R.dosyalar(i).fonk = fonkozet(D(i).A);
    R.dosyalar(i).gci = D(i).gci;
end
R.fonksiyonlar = mapvals(F);
R.yapilar = mapcounts(Y);
R.operatorler = mapcounts(OP);
R.alanlar = mapcounts(AL);
R.bilinmeyen = B;
R.kullanici_fonk = kmap.Count;
R.profil = PR;
rapor(R, o.Rapor);
[p, n] = fileparts(o.Rapor);
save(fullfile(p, [n, '.mat']), 'R');
if isempty(o.Eslesme)
    o.Eslesme = fullfile(fileparts(D(1).yol), 'ip_envanter_dosyalar.txt');
end
fid = fopen(o.Eslesme, 'w');
for i = 1:numel(D)
    fprintf(fid, '%s %s\n', D(i).id, D(i).yol);
end
ks = keys(kmap);
for i = 1:numel(ks)
    fprintf(fid, '%s %s\n', kmap(ks{i}), ks{i});
end
ks = keys(bmap);
for i = 1:numel(ks)
    fprintf(fid, '%s %s\n', bmap(ks{i}), ks{i});
end
fclose(fid);
fprintf('ip_envanter: %d dosya\n  rapor (yukleyin): %s ve .mat\n  eslesme (sizde kalsin): %s\n', ...
    numel(D), o.Rapor, o.Eslesme);
end

% ====================================================================

function yol = girisdosya(g, i)
if isa(g, 'function_handle')
    g = func2str(g);
    if g(1) == '@'
        error('ip_envanter:arg', 'giris anonim fonksiyon olamaz; fonksiyon adini verin');
    end
end
g = char(g);
if exist(g, 'file') == 2 && ~isempty(regexp(g, '\.m$', 'once'))
    yol = g;
    if isempty(fileparts(g)) || ~any(g(1) == '/\') && isempty(regexp(g, '^[A-Za-z]:', 'once'))
        w = which(g);
        if ~isempty(w)
            yol = w;
        else
            yol = fullfile(pwd, g);
        end
    end
else
    yol = which(g);
    if isempty(yol) || isempty(regexp(yol, '\.m$', 'once'))
        error('ip_envanter:arg', 'giris bir .m dosyasi olarak bulunamadi (%d. giris)', i);
    end
end
end

function [grp, kat, yol, ek] = cozucu_matlab(name, file, repo)
% MATLAB's resolution of a called name in the context of a file
w = whichin(name, file);
[grp, kat, yol] = siniflandir(w, repo);
ek = {};
if strcmp(grp, 'bulunamadi')
    % methods of the toolbox classes that which does not list by name
    c = sinif_metodu(name);
    if ~isempty(c)
        grp = 'Control';
        kat = ['metot: ', c];
        if strcmp(c, 'uss') || strcmp(c, 'ultidyn')
            grp = 'Robust';
        end
        return;
    end
end
if ~any(strcmp(grp, {'kullanici', 'bulunamadi'}))
    try
        W = whichall(name);
    catch
        W = {};
    end
    for i = 1:numel(W)
        [g2, k2] = siniflandir(W{i}, repo);
        if ~strcmp(k2, kat) && ~any(strcmp(g2, {'kullanici', 'bulunamadi'}))
            ek{end + 1} = g2; %#ok<AGROW>
        end
    end
    ek = unique(ek);
end
end

function c = sinif_metodu(name)
% class (of ss, tf, ...) that has a method of this name, or ''
persistent M
if isempty(M)
    M = struct('c', {}, 'm', {});
    cl = {'ss', 'tf', 'zpk', 'frd', 'genss', 'genmat', 'uss', 'ultidyn', 'tunableGain', ...
        'AnalysisPoint', 'realp'};
    for i = 1:numel(cl)
        try
            M(end + 1) = struct('c', cl{i}, 'm', {methods(cl{i})}); %#ok<AGROW>
        catch
        end
    end
end
c = '';
for i = 1:numel(M)
    if any(strcmp(name, M(i).m))
        c = M(i).c;
        return;
    end
end
end

function w = whichin(varargin)
% which(name, 'in', file) in a workspace holding no other names
w = '';
try
    w = which(varargin{1}, 'in', varargin{2});
catch
end
if isempty(w)
    try
        w = which(varargin{1});
    catch
    end
end
end

function W = whichall(varargin)
W = which(varargin{1}, '-all');
end

function [grp, kat, yol] = siniflandir(w, repo)
% group / category of a which() answer
yol = '';
w = strtrim(regexprep(char(w), '\s+%.*$', ''));
if isempty(w)
    grp = 'bulunamadi';
    kat = '';
    return;
end
yer = '';
t = regexp(w, '^built-in \((.*)\)$', 'tokens', 'once');
if ~isempty(t)
    p = t{1};
    yer = ' (yerlesik)';
elseif ~isempty(regexp(w, '(is a built-in method|built-in function)', 'once'))
    grp = 'MATLAB';
    kat = 'MATLAB (yerlesik)';
    return;
elseif ~isempty(regexp(w, 'is a Java method', 'once'))
    grp = 'diger';
    kat = 'java';
    return;
elseif ~isempty(regexp(w, 'is a variable', 'once'))
    grp = 'bulunamadi';
    kat = '';
    return;
else
    p = w;
end
pn = strrep(p, '\', '/');
mr = strrep(matlabroot, '\', '/');
rp = strrep(repo, '\', '/');
if strncmpi(pn, [mr, '/'], numel(mr) + 1)
    parts = strsplit(pn(numel(mr) + 2:end), '/');
    if numel(parts) >= 3 && strcmp(parts{1}, 'toolbox')
        switch parts{2}
            case 'matlab'
                grp = 'MATLAB';
                kat = ['MATLAB/', parts{3}];
            case 'control'
                grp = 'Control';
                kat = ['Control/', parts{3}];
            case 'robust'
                grp = 'Robust';
                kat = ['Robust/', parts{3}];
            case 'shared'
                if strncmp(parts{3}, 'controllib', 10)
                    grp = 'Control';
                    kat = ['Control/shared/', parts{3}];
                else
                    grp = 'diger';
                    kat = ['shared/', parts{3}];
                end
            otherwise
                grp = 'diger';
                kat = parts{2};
        end
    else
        grp = 'MATLAB';
        kat = ['MATLAB/', parts{1}];
    end
    kat = [kat, yer];
elseif kutuphane(pn, repo)
    grp = 'ctrl';
    kat = ['depo/', regexprep(pn(numel(rp) + 2:end), '/[^/]*$', '')];
else
    grp = 'kullanici';
    kat = '';
    yol = p;
end
end

function t = kutuphane(pn, repo)
% a file of this repository's own library folders (user files placed
% elsewhere in the repository stay user files)
pn = lower(strrep(pn, '\', '/'));
rp = lower(strrep(repo, '\', '/'));
d = {'matlab/ctrl/', 'matlab/faz1/', 'matlab/n0/', 'matlab/n4/', 'matlab/ref/', 'mex/'};
t = false;
for i = 1:numel(d)
    q = [rp, '/', d{i}];
    t = t || strncmp(pn, q, numel(q));
end
end

function ids = cc_ids(yol)
% checkcode message ids and lines (no message texts: they name variables)
ids = struct('id', {}, 'ln', {});
try
    m = checkcode(yol, '-id');
    for i = 1:numel(m)
        ids(end + 1) = struct('id', m(i).id, 'ln', m(i).line); %#ok<AGROW>
    end
catch err
    ids = struct('id', ['(checkcode yok: ', err.identifier, ')'], 'ln', 0);
end
end

function G = gci_kiyas(yol, A)
% MATLAB's own call list (getcallinfo) against the scanner's
G = struct('durum', '', 'ortak', 0, 'yalniz_ipc', {{}}, 'yalniz_matlab', {{}});
try
    ci = getcallinfo(yol);
catch err
    G.durum = ['getcallinfo yok: ', err.identifier];
    return;
end
M = {};
try
    for i = 1:numel(ci)
        c = ci(i).calls;
        fs = fieldnames(c);
        for j = 1:numel(fs)
            if strcmp(fs{j}, 'atCalls')
                continue;            % @f: compared through the call list below
            end
            x = c.(fs{j});
            if ~isstruct(x) || ~isfield(x, 'names') || ~isfield(x, 'lines')
                continue;
            end
            for q = 1:numel(x.names)
                nm = regexprep(char(x.names{q}), '^.*>', '');
                M{end + 1} = sprintf('%s|%d', nm, x.lines(q)); %#ok<AGROW>
            end
        end
    end
catch err
    G.durum = ['getcallinfo bicimi farkli: ', err.identifier];
    return;
end
ev = A.ev;
ev = ev(strcmp({ev.t}, 'cagri') & ~strcmp({ev.how}, 'metin') & ~strcmp({ev.how}, '@'));
I = arrayfun(@(e) sprintf('%s|%d', e.s, e.ln), ev, 'UniformOutput', false);
I = unique(I);
M = unique(M);
G.durum = 'tamam';
G.ortak = numel(intersect(I, M));
G.yalniz_ipc = setdiff(I, M);
G.yalniz_matlab = setdiff(M, I);
end

function G = gci_temizle(G, A, yol, cache, coz)
% names in the getcallinfo differences: MATLAB/toolbox names stay, user
% and local names become <kullanici> / <yerel>
for side = 1:2
    if side == 1
        L = G.yalniz_ipc;
    else
        L = G.yalniz_matlab;
    end
    for q = 1:numel(L)
        p = strsplit(L{q}, '|');
        nm = p{1};
        if any(strcmp(nm, A.local))
            nm = '<yerel>';
        else
            key = [nm, '|', fileparts(yol)];
            if ~isKey(cache, key)
                r = struct('grp', '', 'kat', '', 'yol', '', 'ek', {{}});
                [r.grp, r.kat, r.yol, r.ek] = coz(nm, yol);
                cache(key) = r;
            end
            r = cache(key);
            if any(strcmp(r.grp, {'kullanici', 'bulunamadi'}))
                nm = '<kullanici>';
            end
        end
        L{q} = [nm, '|', p{2}];
    end
    if side == 1
        G.yalniz_ipc = L;
    else
        G.yalniz_matlab = L;
    end
end
end

function ops = ctrl_islemleri(repo)
% the operations ctrl_eval implements (case labels of its switch op)
ops = {};
try
    P = ipc_parse(fileread(fullfile(repo, 'matlab', 'ctrl', 'ctrl_eval.m')));
    ops = caselabels(P.funcs{1}.a{1});
catch
end
end

function L = caselabels(b)
L = {};
for i = 1:numel(b.a)
    s = b.a{i};
    if strcmp(s.k, 'switch') && strcmp(s.a{1}.k, 'id') && strcmp(s.a{1}.s, 'op')
        for j = 2:numel(s.a)
            c = s.a{j};
            if strcmp(c.k, 'case')
                e = c.a{1};
                if strcmp(e.k, 'str')
                    L{end + 1} = e.s; %#ok<AGROW>
                elseif strcmp(e.k, 'cell')
                    for r = 1:numel(e.a)
                        for q = 1:numel(e.a{r}.a)
                            if strcmp(e.a{r}.a{q}.k, 'str')
                                L{end + 1} = e.a{r}.a{q}.s; %#ok<AGROW>
                            end
                        end
                    end
                end
            end
        end
    end
end
end

function L = kullanici_listesi(repo)
% names in docs/faz0b_fonksiyon_listesi.md (table rows and section 4)
L = {};
try
    t = fileread(fullfile(repo, 'docs', 'faz0b_fonksiyon_listesi.md'));
catch
    return;
end
r = regexp(t, '(?m)^\|\s*\d+\s*\|\s*[''`]([A-Za-z]\w*)[''`]', 'tokens');
L = cellfun(@(c) c{1}, r, 'UniformOutput', false);
c = regexp(t, '## 4\.[\s\S]*?```\s*([^`]*)```', 'tokens', 'once');
if ~isempty(c)
    L = [L, regexp(c{1}, '[A-Za-z]\w*', 'match')];
end
L = unique(L);
end

function Y = addref(Y, key, ref)
if isKey(Y, key)
    v = Y(key);
else
    v = {};
end
v{end + 1} = ref;
Y(key) = v;
end

function S = mapcounts(M)
k = keys(M);
S = struct('ad', k, 'n', 0, 'refs', {{}});
for i = 1:numel(k)
    S(i).n = numel(M(k{i}));
    S(i).refs = M(k{i});
end
end

function S = mapvals(M)
k = keys(M);
S = struct('ad', {}, 'grp', {}, 'kat', {}, 'ek', {}, 'n', {}, 'refs', {}, 'bicim', {}, ...
    'ctrl', {}, 'liste', {});
for i = 1:numel(k)
    x = M(k{i});
    [u, ~, j] = unique(x.bicim);
    c = accumarray(j(:), 1);
    x.bicim = cellfun(@(a, b) sprintf('%s x%d', a, b), u(:)', num2cell(c(:)'), ...
        'UniformOutput', false);
    S(end + 1) = x; %#ok<AGROW>
end
end

function s = bicim(e)
% call form: outputs and argument descriptors
switch e.how
    case '@'
        s = '@ad (tutamac)';
        return;
    case 'metin'
        s = 'ad metin olarak (feval/cellfun)';
        return;
    case 'komut'
        s = ['komut: ', strjoin(e.args, ' ')];
        return;
end
if e.nout == 0
    o = '';
elseif e.nout == 1
    o = 'y = ';
else
    o = sprintf('[%d cikis] = ', e.nout);
end
switch e.how
    case 'id'
        s = [o, 'ad'];
    case '{}'
        s = [o, 'ad{', strjoin(e.args, ', '), '}'];
    otherwise
        s = [o, 'ad(', strjoin(e.args, ', '), ')'];
end
end

function S = fonkozet(A)
S = struct('ana', 0, 'yerel', 0, 'ic_ice', 0, 'betik', 0);
if isempty(A)
    return;
end
t = {A.funcs.tur};
S.ana = sum(strcmp(t, 'ana'));
S.yerel = sum(strcmp(t, 'yerel'));
S.ic_ice = sum(strcmp(t, 'ic ice'));
S.betik = sum(strcmp(t, 'betik'));
end

function PR = calistir(H, tekrar, taranan, repo)
% timing and one profiled run of each handle
PR = struct('sure', zeros(1, numel(H)), 'tablo', [], 'kendi', NaN, 'toplam', NaN, 'hata', '');
no = ones(1, numel(H));
for i = 1:numel(H)
    try
        no(i) = cagir(H{i}, 0);
        t = zeros(1, tekrar);
        for r = 1:tekrar
            t0 = tic;
            cagir(H{i}, no(i));
            t(r) = toc(t0);
        end
        PR.sure(i) = median(t);
    catch err
        PR.hata = sprintf('%d. tutamac hata verdi: %s', i, hatakimlik(err));
        PR.sure(i) = NaN;
    end
end
try
    profile('clear');
    profile('on', '-detail', 'builtin');
    for i = 1:numel(H)
        try
            cagir(H{i}, no(i));
        catch
        end
    end
    profile('off');
    I = profile('info');
    profile('clear');
catch err
    PR.hata = ['profil alinamadi: ', hatakimlik(err)];
    return;
end
FT = I.FunctionTable;
mr = lower(strrep(matlabroot, '\', '/'));
tl = lower(strrep(taranan, '\', '/'));
user = false(1, numel(FT));
for i = 1:numel(FT)
    fn = lower(strrep(FT(i).FileName, '\', '/'));
    if isempty(fn)
        user(i) = ~isempty(regexpi(FT(i).Type, 'anonymous', 'once'));
    else
        user(i) = any(strcmp(fn, tl)) || ...
            (~strncmp(fn, [mr, '/'], numel(mr) + 1) && ~kutuphane(fn, repo));
    end
end
T = containers.Map();
kendi = 0;
for i = find(user)
    ch = FT(i).Children;
    kendi = kendi + FT(i).TotalTime - sum([ch.TotalTime]);
    for c = 1:numel(ch)
        j = ch(c).Index;
        if user(j)
            continue;
        end
        nm = FT(j).FunctionName;
        if isKey(T, nm)
            x = T(nm);
        else
            [g, k] = siniflandir(FT(j).FileName, repo);
            if isempty(FT(j).FileName)
                g = 'MATLAB';
                k = 'yerlesik';
            end
            x = struct('ad', nm, 'tur', FT(j).Type, 'grp', g, 'kat', k, 'n', 0, 'sure', 0);
        end
        x.n = x.n + ch(c).NumCalls;
        x.sure = x.sure + ch(c).TotalTime;
        T(nm) = x;
    end
end
v = values(T);
if isempty(v)
    PR.tablo = struct('ad', {}, 'tur', {}, 'grp', {}, 'kat', {}, 'n', {}, 'sure', {});
else
    PR.tablo = [v{:}];
    [~, s] = sort([PR.tablo.sure], 'descend');
    PR.tablo = PR.tablo(s);
end
PR.kendi = kendi;
PR.toplam = kendi + sum([PR.tablo.sure]);
end

function s = hatakimlik(err)
% error identifiers of MATLAB/toolboxes only (user ids may name things)
s = err.identifier;
if isempty(regexp(s, '^(MATLAB|Control|Robust|Octave|ctrl|ipc|Controllib|Ident|SimulinkFixedPoint):', ...
        'once'))
    s = '<kullanici hata kimligi>';
end
end

function no = cagir(h, no)
% no = 0: two outputs when the function gives them ([c, ceq] = nonlcon(x)),
% else one; returns the count used
if no == 2 || no == 0
    try
        [~, ~] = h();
        no = 2;
        return;
    catch err
        if no == 2 || ~any(strcmp(err.identifier, {'MATLAB:TooManyOutputs', 'MATLAB:maxlhs', ...
                'MATLAB:unassignedOutputs', 'Octave:invalid-fun-call'}))
            rethrow(err);
        end
    end
end
h();
no = 1;
end

% ------------------------------------------------------------- report

function rapor(R, yol)
fid = fopen(yol, 'w');
if fid < 0
    error('ip_envanter:dosya', 'rapor dosyasi acilamadi');
end
c = onCleanup(@() fclose(fid));
w = @(varargin) fprintf(fid, varargin{:});
w('ip_envanter raporu - %s\n', R.tarih);
w('MATLAB %s\n', R.matlab);
w('(yalniz dil yapilari, MATLAB/arac kutusu fonksiyon adlari, secenek sozcukleri ve satir\n');
w(' numaralari; dosyalar D.., kullanici fonksiyonlari K.., cozulemeyen adlar B..)\n\n');

w('== 1. Dosyalar\n');
w('dosya  satir  kod  ana yerel ic-ice betik | ayristirma | getcallinfo kiyasi\n');
D = R.dosyalar;
for i = 1:numel(D)
    f = D(i).fonk;
    if isempty(D(i).hata)
        h = 'tamam';
    else
        h = ['HATA ', D(i).hata];
    end
    g = D(i).gci;
    if isempty(g)
        gs = '-';
    elseif strcmp(g.durum, 'tamam')
        gs = sprintf('ortak %d, yalniz ipc %d, yalniz MATLAB %d', g.ortak, numel(g.yalniz_ipc), ...
            numel(g.yalniz_matlab));
    else
        gs = g.durum;
    end
    w('%-5s %6d %4d %4d %5d %6d %5d | %s | %s\n', D(i).id, D(i).satir, D(i).kod, f.ana, f.yerel, ...
        f.ic_ice, f.betik, h, gs);
end
w('kullanici fonksiyonu (takip edilen): %d\n', R.kullanici_fonk);
% getcallinfo differences
for i = 1:numel(D)
    g = D(i).gci;
    if isempty(g) || ~strcmp(g.durum, 'tamam')
        continue;
    end
    F = R.fonksiyonlar;
    for side = 1:2
        if side == 1
            L = g.yalniz_ipc;
            lab = 'yalniz ipc';
        else
            L = g.yalniz_matlab;
            lab = 'yalniz getcallinfo';
        end
        for q = 1:numel(L)
            p = strsplit(L{q}, '|');
            w('   fark %s:%s %s: %s\n', D(i).id, p{2}, lab, p{1});
        end
    end
end

w('\n== 2. MATLAB / arac kutusu fonksiyonlari\n');
w('(ctrl: ctrl_eval''de var; liste: faz0b_fonksiyon_listesi''nde var; asiri: ayni adli diger\n');
w(' tanimlarin gruplari, cagrinin turu calisma aninda nesneye gore secilir)\n');
F = R.fonksiyonlar;
grps = {'MATLAB', 'Control', 'Robust', 'ctrl', 'diger'};
for gi = 1:numel(grps)
    x = F(strcmp({F.grp}, grps{gi}));
    if isempty(x)
        continue;
    end
    [~, s] = sort(lower({x.ad}));
    x = x(s);
    w('-- %s (%d fonksiyon)\n', grps{gi}, numel(x));
    for i = 1:numel(x)
        fl = '';
        if x(i).ctrl
            fl = [fl, ' ctrl']; %#ok<AGROW>
        end
        if x(i).liste
            fl = [fl, ' liste']; %#ok<AGROW>
        end
        if ~isempty(x(i).ek)
            fl = [fl, ' asiri:', strjoin(x(i).ek, ',')]; %#ok<AGROW>
        end
        w('%-22s %5d  %-28s%s\n', x(i).ad, x(i).n, x(i).kat, fl);
        for b = 1:numel(x(i).bicim)
            w('%26s %s\n', '', x(i).bicim{b});
        end
        w('%26s %s\n', '', refs(x(i).refs));
    end
end

w('\n== 3. Dil yapilari\n');
Y = R.yapilar;
[~, s] = sort(lower({Y.ad}));
for i = s
    w('%-42s %5d  %s\n', Y(i).ad, Y(i).n, refs(Y(i).refs));
end

w('\n== 4. Islecler\n');
Y = R.operatorler;
[~, s] = sort(lower({Y.ad}));
for i = s
    w('%-10s %5d  %s\n', Y(i).ad, Y(i).n, refs(Y(i).refs));
end

w('\n== 5. Alan erisimleri (bilinen ozellik adlari; digerleri <alan>)\n');
Y = R.alanlar;
[~, s] = sort(lower({Y.ad}));
for i = s
    w('%-30s %5d  %s\n', Y(i).ad, Y(i).n, refs(Y(i).refs));
end

w('\n== 6. MATLAB''in cozemedigi adlar (degisken olarak atanmamis, yolda yok)\n');
if isempty(R.bilinmeyen)
    w('yok\n');
else
    for i = 1:numel(R.bilinmeyen)
        w('%s\n', R.bilinmeyen{i});
    end
end

w('\n== 7. checkcode ileti kimlikleri\n');
for i = 1:numel(D)
    cc = D(i).cc;
    if isempty(cc)
        continue;
    end
    [u, ~, j] = unique({cc.id});
    for q = 1:numel(u)
        ln = [cc(j == q).ln];
        w('%-5s %-28s %4d  satir %s\n', D(i).id, u{q}, numel(ln), ...
            strjoin(arrayfun(@num2str, ln(1:min(8, end)), 'UniformOutput', false), ','));
    end
end

w('\n== 8. Calistirma\n');
PR = R.profil;
if isempty(PR.sure)
    w('(Calistir secenegi verilmedi)\n');
else
    for i = 1:numel(PR.sure)
        w('tutamac %d: %.4g s/cagri (medyan)\n', i, PR.sure(i));
    end
    if ~isempty(PR.hata)
        w('%s\n', PR.hata);
    end
    if ~isempty(PR.tablo)
        w('profil (-detail builtin, sureler profil yukuyle): toplam %.4g s, kullanici kodu kendi %.4g s\n', ...
            PR.toplam, PR.kendi);
        w('%-40s %-18s %-26s %8s %10s %6s\n', 'fonksiyon', 'tur', 'kategori', 'cagri', 'sure s', '%');
        for i = 1:numel(PR.tablo)
            x = PR.tablo(i);
            w('%-40s %-18s %-26s %8d %10.4g %6.1f\n', x.ad, x.tur, x.kat, x.n, x.sure, ...
                100 * x.sure / max(PR.toplam, eps));
        end
    end
end
end

function s = refs(r)
n = numel(r);
s = strjoin(r(1:min(8, n)), ' ');
if n > 8
    s = sprintf('%s (+%d)', s, n - 8);
end
end
