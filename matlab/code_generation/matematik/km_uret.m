function km_uret(cikti, secim)
%KM_URET  Mathematics code-generation tests in one step.
%   km_uret                 all functions, output folder 'out' next to this file
%   km_uret(folder)         all functions, given output folder
%   km_uret(folder, names)  only the listed functions, e.g.
%                           km_uret('', {'ode', 'seyrek_coz'})
%   ('' means the default folder.) It does three things:
%     1. runs every km_<name> function on its input sets in km_girdiler and
%        saves the MATLAB results to km_matematik_ref.mat (a case that
%        errors in MATLAB is recorded with its error identifier/message);
%     2. generates C code (MATLAB Coder, 'lib', C only) for each function in
%        its own folder: <folder>/km_aritmetik, ... ;
%     3. packs the .c/.h files, the .mat file and any error log into
%        <folder>/km_matematik_paket.zip.
%   Upload the zip file to matlab/code_generation/matematik/out/ in the
%   repository. A function that fails code generation is reported in
%   km_hatalar.txt (message text and line in our .m files only) and the
%   other functions still run. The MATLAB results are always made for every
%   function; when only some functions are selected, only those are
%   generated again and the other folders are kept, so the package always
%   holds everything generated so far.
%   Needs MATLAB Coder; works on R2019b and later.

burada = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(cikti)
    cikti = fullfile(burada, 'out');
end
addpath(burada);
addpath(fullfile(fileparts(fileparts(burada)), 'faz1'));
ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
if ~exist(cikti, 'dir')
    mkdir(cikti);
end
rehash;
kopyaKontrol(burada, {'km_girdiler'});
G = km_girdiler();
T = km_tipler();
adlar = fieldnames(G);
kopyaKontrol(burada, strcat('km_', adlar));
if nargin >= 2 && ~isempty(secim)
    if ischar(secim)
        secim = {secim};
    end
    bilinmeyen = setdiff(secim, adlar);
    if ~isempty(bilinmeyen)
        error('km_uret:name', 'Unknown test name: %s (km_girdiler.m defines: %s)', ...
              strjoin(bilinmeyen, ', '), strjoin(adlar', ', '));
    end
    adlar = secim(:);
end

% ---- 1. MATLAB reference results ---------------------------------------
% always for every function (it only takes seconds), so the .mat file never
% holds results of an older version of a test file
refDosya = fullfile(cikti, 'km_matematik_ref.mat');
ref = struct();
tumAdlar = fieldnames(G);
for i = 1:numel(tumAdlar)
    ad = tumAdlar{i};
    fn = str2func(['km_' ad]);
    vakalar = G.(ad);
    kayit = struct('girdi', {}, 'cikti', {}, 'hata', {}, 'uyari', {});
    for k = 1:numel(vakalar)
        kayit(k).girdi = vakalar{k};
        kayit(k).hata = '';
        lastwarn('', '');
        try
            kayit(k).cikti = fn(vakalar{k}{:});
        catch err
            kayit(k).cikti = [];
            kayit(k).hata = sprintf('%s | %s', err.identifier, err.message);
            fprintf('  km_%s case %d: MATLAB error %s\n', ad, k, err.identifier);
        end
        [~, wid] = lastwarn();
        kayit(k).uyari = wid;
    end
    ref.(ad) = kayit;
end
ref.surum = version;
save(refDosya, '-struct', 'ref', '-v7');
fprintf('Reference results: %s\n', refDosya);

% ---- 2. C code -----------------------------------------------------------
cfg = coder.config('lib');
cfg = ayarla(cfg, 'TargetLang', 'C');
cfg = ayarla(cfg, 'GenCodeOnly', true);
cfg = ayarla(cfg, 'GenerateReport', true);
cfg = ayarla(cfg, 'SupportNonFinite', true);
cfg = ayarla(cfg, 'SaturateOnIntegerOverflow', true);
cfg = ayarla(cfg, 'DynamicMemoryAllocation', 'AllVariableSizeArrays');
cfg = ayarla(cfg, 'FilePartitionMethod', 'MapMFileToCFile');
cfg = ayarla(cfg, 'GenerateComments', true);
cfg = ayarla(cfg, 'MATLABSourceComments', true);
cfg = ayarla(cfg, 'GenerateExampleMain', 'DoNotGenerate');
cfg = ayarla(cfg, 'EnableOpenMP', false);

logDosya = fullfile(cikti, 'km_hatalar.txt');
if exist(logDosya, 'file')
    delete(logDosya);
end
for i = 1:numel(adlar)
    ad = ['km_' adlar{i}];
    hedef = fullfile(cikti, ad);
    if exist(hedef, 'dir')
        rmdir(hedef, 's');
    end
    fprintf('codegen %s ... ', ad);
    try
        evalin('base', 'clear kmInfo');
        codegen('-config', cfg, ad, '-args', T.(adlar{i}), '-d', hedef, '-o', ad, ...
                '-reportinfo', 'kmInfo');
        disKaynakEkle(hedef);
        fprintf('ok\n');
    catch err
        fprintf('FAILED (see km_hatalar.txt)\n');
        hataYaz(logDosya, ad, err);
        if exist(hedef, 'dir')
            rmdir(hedef, 's');
        end
    end
end

% ---- 3. package ----------------------------------------------------------
% paths relative to the output folder, one folder per function (the
% functions share file names such as sum.c); every function folder present
% goes in, so a partial rerun still gives the whole package
paket = {'km_matematik_ref.mat'};
tum = fieldnames(G);
for i = 1:numel(tum)
    ad = ['km_' tum{i}];
    d = [dir(fullfile(cikti, ad, '*.c')); dir(fullfile(cikti, ad, '*.h'))];
    for j = 1:numel(d)
        paket{end + 1} = [ad '/' d(j).name]; %#ok<AGROW>
    end
end
if exist(logDosya, 'file')
    paket{end + 1} = 'km_hatalar.txt';
end
zipDosya = fullfile(cikti, 'km_matematik_paket.zip');
zip(zipDosya, paket, cikti);
fprintf('Package: %s\n', zipDosya);
end

function T = km_tipler()
% input types for code generation (variable size where the tests vary it)
dmat = coder.typeof(0, [Inf Inf], [1 1]);
drow = coder.typeof(0, [1 Inf], [0 1]);
dcol = coder.typeof(0, [Inf 1], [1 0]);
zrow = coder.typeof(complex(0), [1 Inf], [0 1]);
T = struct( ...
    'aritmetik',  {{dmat, drow, 0}}, ...
    'trig',       {{drow, zrow}}, ...
    'ozel',       {{drow, drow}}, ...
    'bessel',     {{drow, 0}}, ...
    'polinom',    {{drow, drow, drow, drow}}, ...
    'lineer',     {{dmat, dcol, dmat}}, ...
    'kucukcoz',   {{dmat, dcol}}, ...
    'ayristir',   {{dmat, dmat}}, ...
    'ozdeger',    {{dmat}}, ...
    'rasgele',    {{0, 0}}, ...
    'ara1',       {{drow, drow, drow}}, ...
    'ara2',       {{dmat, drow, drow}}, ...
    'optim',      {{0, 0, 0}}, ...
    'integral',   {{0, 0, drow, drow}}, ...
    'ode',        {{0, 0, zeros(2, 1)}}, ...
    'fourier',    {{drow, dmat, drow, drow}}, ...
    'seyrek',     {{drow, drow, drow, 0, 0, dcol}}, ...
    'seyrek_coz', {{drow, drow, drow, 0, dcol}}, ...
    'ek',         {{dmat, drow, drow}});
end

function cfg = ayarla(cfg, ad, deger)
% set a configuration property only if this MATLAB release has it
if isprop(cfg, ad)
    cfg.(ad) = deger;
end
end

function hataYaz(logDosya, ad, err)
% codegen messages: type, text and line in our own .m files
fid = fopen(logDosya, 'a');
fprintf(fid, '== %s ==\n%s\n', ad, err.message);
try
    info = evalin('base', 'kmInfo');
    for k = 1:numel(info.Messages)
        m = info.Messages(k);
        satir = 0;
        try
            metin = m.File.Text;
            satir = 1 + sum(metin(1:max(m.StartIndex, 1)) == newline);
            [~, dosya] = fileparts(m.File.Path);
        catch
            dosya = '?';
        end
        fprintf(fid, '  [%s] %s.m:%d  %s\n', m.Type, dosya, satir, m.Text);
    end
catch
    fprintf(fid, '  (no message list in this release; open the codegen report)\n');
end
fprintf(fid, '\n');
fclose(fid);
end

function disKaynakEkle(hedef)
% Sparse solvers call CXSparse, whose sources are not written into the
% codegen folder. packNGo collects every file the build needs; the ones
% missing from the folder are copied in so the folder builds on its own.
h = dir(fullfile(hedef, '*.h'));
gerek = false;
for k = 1:numel(h)
    if ~isempty(strfind(fileread(fullfile(hedef, h(k).name)), '"cs.h"')) %#ok<STREMP>
        gerek = true;
        break;
    end
end
if ~gerek
    return;
end
b = load(fullfile(hedef, 'buildInfo.mat'));
pz = [tempname '.zip'];
packNGo(b.buildInfo, 'packType', 'flat', 'fileName', pz);
gec = tempname;
unzip(pz, gec);
d = [dir(fullfile(gec, '*.c')); dir(fullfile(gec, '*.h'))];
for k = 1:numel(d)
    if ~exist(fullfile(hedef, d(k).name), 'file')
        copyfile(fullfile(gec, d(k).name), hedef);
    end
end
delete(pz);
rmdir(gec, 's');
end

function kopyaKontrol(burada, adlar)
% Every test file must be the copy next to this script. An older copy in
% the current folder or earlier on the path would hide it, and MATLAB
% would quietly run the old tests.
for i = 1:numel(adlar)
    w = which(adlar{i});
    if isempty(w)
        error('km_uret:missing', ['%s.m was not found next to km_uret.m; ' ...
            'update the whole folder from the repository.'], adlar{i});
    end
    if ~strcmpi(fileparts(w), burada)
        error('km_uret:shadow', ['The %s.m in use is not the copy next to ' ...
            'km_uret.m: an older copy in the current folder or earlier on the ' ...
            'path hides it. Delete or rename that copy (which -all %s lists ' ...
            'them), then run km_uret again.'], adlar{i}, adlar{i});
    end
end
end
