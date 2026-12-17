function kg_uret(cikti)
%KG_URET  Language Fundamentals code-generation tests in one step.
%   kg_uret  (or kg_uret(folder)) does three things:
%     1. runs every kg_<name> function (kg_matris, kg_veri, kg_islec,
%        kg_dongu, kg_metin, kg_eksik, kg_program, kg_hata) on the input
%        sets in kg_girdiler and saves the MATLAB results to
%        kg_temel_ref.mat (a case that errors in MATLAB is recorded with
%        its error identifier and message);
%     2. generates C code (MATLAB Coder, 'lib', C only) for each function in
%        its own folder: <folder>/kg_matris, ... (not for kg_hata, whose
%        cases all end in errors);
%     3. packs the .c/.h files, the .mat file and any error log into
%        <folder>/kg_temel_paket.zip.
%   The default folder is 'out' next to this file. Upload the zip file to
%   matlab/code_generation/temel/out/ in the repository.
%   A function that fails code generation is reported in kg_hatalar.txt
%   (message text and line only) and the other functions still run.
%   Needs MATLAB Coder; works on R2019b and later.

burada = fileparts(mfilename('fullpath'));
if nargin < 1
    cikti = fullfile(burada, 'out');
end
addpath(burada);
addpath(fullfile(fileparts(fileparts(burada)), 'faz1'));
ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
if ~exist(cikti, 'dir')
    mkdir(cikti);
end

% ---- 1. MATLAB reference results ---------------------------------------
rehash;
kopyaKontrol(burada, {'kg_girdiler'});
G = kg_girdiler();
adlar = fieldnames(G);
kopyaKontrol(burada, strcat('kg_', adlar));
ref = struct();
for i = 1:numel(adlar)
    ad = adlar{i};
    fn = str2func(['kg_' ad]);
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
        end
        [~, wid] = lastwarn();
        kayit(k).uyari = wid;
    end
    ref.(ad) = kayit;
end
ref.surum = version;
refDosya = fullfile(cikti, 'kg_temel_ref.mat');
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

dmat  = coder.typeof(0, [Inf Inf], [1 1]);
drow  = coder.typeof(0, [1 Inf], [0 1]);
crow  = coder.typeof('a', [1 Inf], [0 1]);
i32r  = coder.typeof(int32(0), [1 Inf], [0 1]);
u8r   = coder.typeof(uint8(0), [1 Inf], [0 1]);
giris = struct( ...
    'matris', {{dmat, drow, 0}}, ...
    'veri',   {{drow, i32r, u8r, crow}}, ...
    'islec',  {{dmat, dmat, drow, drow}}, ...
    'dongu',  {{0, drow, crow}}, ...
    'metin',  {{crow, drow}}, ...
    'eksik',  {{drow, dmat}}, ...
    'program', {{drow, crow}});

logDosya = fullfile(cikti, 'kg_hatalar.txt');
if exist(logDosya, 'file')
    delete(logDosya);
end
% paths relative to the output folder, so the zip keeps one folder per
% function (the functions share file names such as fliplr.c)
paket = {'kg_temel_ref.mat'};
for i = 1:numel(adlar)
    if ~isfield(giris, adlar{i})
        continue;                       % kg_hata: MATLAB results only
    end
    ad = ['kg_' adlar{i}];
    hedef = fullfile(cikti, ad);
    fprintf('codegen %s ... ', ad);
    try
        evalin('base', 'clear kgInfo');
        codegen('-config', cfg, ad, '-args', giris.(adlar{i}), '-d', hedef, '-o', ad, ...
                '-reportinfo', 'kgInfo');
        fprintf('ok\n');
        d = [dir(fullfile(hedef, '*.c')); dir(fullfile(hedef, '*.h'))];
        for j = 1:numel(d)
            paket{end + 1} = [ad '/' d(j).name]; %#ok<AGROW>
        end
    catch err
        fprintf('FAILED (see kg_hatalar.txt)\n');
        hataYaz(logDosya, ad, err);
    end
end
if exist(logDosya, 'file')
    paket{end + 1} = 'kg_hatalar.txt';
end

% ---- 3. package ----------------------------------------------------------
zipDosya = fullfile(cikti, 'kg_temel_paket.zip');
zip(zipDosya, paket, cikti);
fprintf('Package: %s\n', zipDosya);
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
    info = evalin('base', 'kgInfo');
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

function kopyaKontrol(burada, adlar)
% Every test file must be the copy next to this script. An older copy in
% the current folder or earlier on the path would hide it, and MATLAB
% would quietly run the old tests.
for i = 1:numel(adlar)
    w = which(adlar{i});
    if isempty(w)
        error('kg_uret:missing', ['%s.m was not found next to kg_uret.m; ' ...
            'update the whole folder from the repository.'], adlar{i});
    end
    if ~strcmpi(fileparts(w), burada)
        error('kg_uret:shadow', ['The %s.m in use is not the copy next to ' ...
            'kg_uret.m: an older copy in the current folder or earlier on the ' ...
            'path hides it. Delete or rename that copy (which -all %s lists ' ...
            'them), then run kg_uret again.'], adlar{i}, adlar{i});
    end
end
end
