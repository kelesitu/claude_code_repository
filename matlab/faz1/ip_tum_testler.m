function ip_tum_testler(varargin)
%IP_TUM_TESTLER  Every Windows check in one command, every report in one zip.
%
%   ip_tum_testler()                     all parts below
%   ip_tum_testler('Atla', {'hiz'})      skip parts (any of the names below)
%   ip_tum_testler('Ref', {'temel4'})    reference categories to generate
%                                        anew (default: temel4)
%   ip_tum_testler('Ref', {})            no reference data
%
%   Parts, in this order:
%     ref   ip_ref_run for the categories of 'Ref' (MATLAB's own results on
%           fixed inputs; matlab/ref/out/ref_<category>.mat)
%     mex   ipc_mex_test     converter test functions, MEX against MATLAB
%     ctrl  ipc_ctrl_test    Control test functions, MEX against MATLAB
%     hiz   ip_hiz_dogruluk  speed and accuracy of kg_* / km_* against
%                            MATLAB and MATLAB Coder
%   A part that fails does not stop the others: its error identifier and
%   message (with file paths removed) go into the summary.
%
%   Writes matlab/faz1/out/tum_raporlar.zip: the reports of the parts that
%   ran, the new reference files and tum_ozet.txt (what ran, how long,
%   errors). Paths inside the zip are relative to the repository. Send
%   back only this zip. Nothing of your own code is read or stored.

o = struct('Atla', {{}}, 'Ref', {{'temel4'}});
for i = 1:2:numel(varargin)
    k = find(strcmpi(varargin{i}, fieldnames(o)), 1);
    if isempty(k) || i == numel(varargin)
        error('ip_tum_testler:option', 'Unknown option or missing value: %s', ...
            char(string(varargin{i})));
    end
    f = fieldnames(o);
    o.(f{k}) = varargin{i + 1};
end
if ischar(o.Atla)
    o.Atla = {o.Atla};
end
if ischar(o.Ref)
    o.Ref = {o.Ref};
end

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(here);
addpath(fullfile(root, 'matlab', 'ref'));
outdir = fullfile(here, 'out');
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

parts = {'ref', 'mex', 'ctrl', 'hiz'};
rapor = {'', fullfile('matlab', 'faz1', 'out', 'ipc_mex_rapor.txt'), ...
    fullfile('matlab', 'faz1', 'out', 'ipc_ctrl_rapor.txt'), ...
    {fullfile('matlab', 'faz1', 'out', 'hiz_dogruluk_rapor.txt'), ...
    fullfile('matlab', 'faz1', 'out', 'hiz_dogruluk.mat')}};
ozet = {};
dosyalar = {};
t_all = tic;
for i = 1:numel(parts)
    p = parts{i};
    if any(strcmpi(p, o.Atla)) || (strcmp(p, 'ref') && isempty(o.Ref))
        ozet{end + 1} = sprintf('%-5s atlandi', p); %#ok<AGROW>
        continue;
    end
    fprintf('\n===== ip_tum_testler: %s =====\n', p);
    t0 = tic;
    hata = '';
    try
        switch p
            case 'ref'
                ip_ref_run(o.Ref{:}, 'Resume', false);
            case 'mex'
                ipc_mex_test();
            case 'ctrl'
                ipc_ctrl_test();
            case 'hiz'
                ip_hiz_dogruluk();
        end
    catch err
        hata = sprintf('%s: %s', err.identifier, yolsuz(err.message));
    end
    sure = toc(t0);
    if isempty(hata)
        ozet{end + 1} = sprintf('%-5s tamam  %.0f s', p, sure); %#ok<AGROW>
    else
        ozet{end + 1} = sprintf('%-5s HATA   %.0f s  %s', p, sure, hata); %#ok<AGROW>
    end
    % the files of this part
    if strcmp(p, 'ref')
        r = {fullfile('matlab', 'ref', 'out', 'ref_ozet.txt')};
        for k = 1:numel(o.Ref)
            r{end + 1} = fullfile('matlab', 'ref', 'out', ['ref_' o.Ref{k} '.mat']); %#ok<AGROW>
        end
    else
        r = rapor{i};
        if ischar(r)
            r = {r};
        end
    end
    for k = 1:numel(r)
        if exist(fullfile(root, r{k}), 'file')
            dosyalar{end + 1} = r{k}; %#ok<AGROW>
        else
            ozet{end + 1} = sprintf('      dosya yok: %s', strrep(r{k}, '\', '/')); %#ok<AGROW>
        end
    end
end

% summary
fo = fullfile(outdir, 'tum_ozet.txt');
fid = fopen(fo, 'w');
fprintf(fid, 'ip_tum_testler  %s  MATLAB %s  %s  toplam %.0f s\n', ...
    datestr(now, 31), version, computer, toc(t_all));
for k = 1:numel(ozet)
    fprintf(fid, '%s\n', ozet{k});
end
fclose(fid);
dosyalar{end + 1} = fullfile('matlab', 'faz1', 'out', 'tum_ozet.txt');

zf = fullfile(outdir, 'tum_raporlar.zip');
if exist(zf, 'file')
    delete(zf);
end
zip(zf, dosyalar, root);
fprintf('\nip_tum_testler bitti (%.0f s):\n', toc(t_all));
for k = 1:numel(ozet)
    fprintf('  %s\n', ozet{k});
end
fprintf('Gonderilecek dosya: matlab/faz1/out/tum_raporlar.zip\n');
end

function s = yolsuz(s)
% file paths out of a message: drive paths, UNC paths and absolute
% Unix paths become <yol>
s = regexprep(s, '<a href=[^>]*>|</a>', '');
s = regexprep(s, '[A-Za-z]:[\\/][^\s''"<>|]*', '<yol>');
s = regexprep(s, '\\\\[^\s''"<>|]+', '<yol>');
s = regexprep(s, '(?<![\w.])/(?:[^\s/''"<>|]+/)+[^\s''"<>|]*', '<yol>');
end
