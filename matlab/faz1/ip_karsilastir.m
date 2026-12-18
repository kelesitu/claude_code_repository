function S = ip_karsilastir(dosya, girdiler, varargin)
%IP_KARSILASTIR  Build a MATLAB function as C MEX and compare it with MATLAB.
%
%   S = ip_karsilastir('amac.m', {{x1}, {x2, p}})
%
%   converts amac.m with ipc_build to amac_c.<mexext>, calls amac and
%   amac_c on every input case (a cell of argument lists) and compares
%   every output: class, size, NaN/Inf pattern, largest absolute and
%   relative difference and the distance in ulp. Structs and cells are
%   compared field by field. If MATLAB errors, the MEX must error with the
%   same identifier.
%
%   Options (name/value):
%     'Ekler'   other .m files the function calls (converted together)
%     'Nout'    number of outputs to request (default: nargout of the
%               function, at least 1)
%     'Tekrar'  calls per case for timing (default 1)
%     'Tol'     relative tolerance for "close" (default 1e-12)
%     'Derle'   false: use the MEX built before (default true)
%     'Uyum'    Control results of the MEX during the comparison (see
%               ctrl_uyum): 'matlab' (default) follows MATLAB's procedure
%               where the ctrl library is more accurate (stepinfo on
%               MATLAB's time grid), so differences show the conversion;
%               'kesin' compares the production results
%     'Profil'  true (default): after the comparison every case runs
%               once more (Tekrar calls) with the time per MATLAB / Control
%               function inside the MEX measured; the report lists them,
%               slowest first, and the rest (code converted inline:
%               loops, indexing, element-wise expressions), input and
%               output conversion. Only MATLAB and toolbox function names
%               appear, never those of your functions.
%     other name/value pairs go to ipc_build (e.g. 'Ctrl', false)
%
%   S.ozet   one line per case and output: ESIT (bit-exact), YAKIN (within
%            Tol), FARKLI
%   S.sonuc  struct array: case, output, durum, maxAbs, maxRel, maxUlp,
%            tMatlab, tMex (seconds per call)
%   The report is also written to <name>_karsilastirma.txt next to the
%   MEX file.
%
%   Random numbers: when the function uses them, the global stream is put
%   in the same state before the MATLAB call and the MEX call.
%
%   See also ipc_build.

o = struct('Ekler', {{}}, 'Nout', [], 'Tekrar', 1, 'Tol', 1e-12, 'Derle', true, ...
           'Uyum', 'matlab', 'Profil', true);
bo = {};
for i = 1:2:numel(varargin)
    if isfield(o, varargin{i})
        o.(varargin{i}) = varargin{i + 1};
    else
        bo(end + 1:end + 2) = varargin(i:i + 1); %#ok<AGROW>
    end
end
if ischar(o.Ekler), o.Ekler = {o.Ekler}; end
if ~iscell(girdiler) || (~isempty(girdiler) && ~iscell(girdiler{1}))
    girdiler = {girdiler};          % a single argument list
end

ipc_kutuphane_disari();   % kutuphane must not shadow MATLAB functions
dosya = which(dosya);
[klasor, ad] = fileparts(dosya);
fM = str2func(ad);
fC = str2func([ad '_c']);
if o.Derle
    R = ipc_build([{dosya}, o.Ekler], 'Out', klasor, bo{:});
    if ~isempty(R.missing)
        fprintf('Not in the C library (error if reached): %s\n', strjoin(R.missing, ', '));
    end
    clear([ad '_c']);   % load the new MEX
end
nout = o.Nout;
if isempty(nout)
    nout = max(1, abs(nargout(fM)));
end

eskiUyum = '';
if exist('ctrl_uyum', 'file')
    eskiUyum = ctrl_uyum();
    ctrl_uyum(o.Uyum);
end
geriAl = onCleanup(@() uyumGeri(eskiUyum)); %#ok<NASGU>
satir = {sprintf('ctrl_uyum: %s', o.Uyum)};
if o.Derle && ~isempty(R.calls)
    % names of the MATLAB / toolbox functions the converted code calls
    satir{end + 1} = ['calls: ' strjoin(sort(R.calls(:)'), ', ')];
end
sonuc = struct('vaka', {}, 'cikti', {}, 'durum', {}, 'maxAbs', {}, 'maxRel', {}, ...
               'maxUlp', {}, 'tMatlab', {}, 'tMex', {});
for v = 1:numel(girdiler)
    arg = girdiler{v};
    durum0 = rng;
    [yM, eM, tM] = cagir(fM, arg, nout, o.Tekrar, durum0);
    [yC, eC, tC] = cagir(fC, arg, nout, o.Tekrar, durum0);
    if ~isempty(eM) || ~isempty(eC)
        if ~isempty(eM) && ~isempty(eC) && strcmp(eM.identifier, eC.identifier)
            d = 'ESIT';
        else
            d = 'FARKLI';
        end
        satir{end + 1} = sprintf('case %d: error  MATLAB [%s]  MEX [%s]  %s', v, ...
            hataAdi(eM), hataAdi(eC), d); %#ok<AGROW>
        sonuc(end + 1) = struct('vaka', v, 'cikti', 0, 'durum', d, 'maxAbs', NaN, ...
            'maxRel', NaN, 'maxUlp', NaN, 'tMatlab', tM, 'tMex', tC); %#ok<AGROW>
        continue;
    end
    for k = 1:nout
        f = struct('fark', {{}}, 'abs', 0, 'rel', 0, 'ulp', 0);
        f = kiyas(yM{k}, yC{k}, sprintf('out%d', k), f);
        if ~isempty(f.fark)
            d = 'FARKLI';
        elseif f.ulp == 0
            d = 'ESIT';
        elseif f.rel <= o.Tol
            d = 'YAKIN';
        else
            d = 'FARKLI';
        end
        satir{end + 1} = sprintf(['case %d out%d: %-6s maxAbs %.3g  maxRel %.3g  maxUlp %g' ...
            '  t(MATLAB) %.3g ms  t(MEX) %.3g ms'], v, k, d, f.abs, f.rel, f.ulp, ...
            1e3 * tM, 1e3 * tC); %#ok<AGROW>
        for j = 1:min(numel(f.fark), 10)
            satir{end + 1} = ['    ' f.fark{j}]; %#ok<AGROW>
        end
        sonuc(end + 1) = struct('vaka', v, 'cikti', k, 'durum', d, 'maxAbs', f.abs, ...
            'maxRel', f.rel, 'maxUlp', f.ulp, 'tMatlab', tM, 'tMex', tC); %#ok<AGROW>
    end
end
d = {sonuc.durum};
satir{end + 1} = sprintf('total: ESIT %d, YAKIN %d, FARKLI %d', sum(strcmp(d, 'ESIT')), ...
    sum(strcmp(d, 'YAKIN')), sum(strcmp(d, 'FARKLI')));
if o.Profil
    satir = [satir, profil(fC, girdiler, nout, max(1, o.Tekrar))];
end
fprintf('%s\n', satir{:});
fid = fopen(fullfile(klasor, [ad '_karsilastirma.txt']), 'w');
fprintf(fid, '%s\n', satir{:});
fclose(fid);
S.ozet = satir(:);
S.sonuc = sonuc;
end

function s = profil(fC, girdiler, nout, tekrar)
% every case once more (tekrar calls each) with the time per MATLAB /
% Control function inside the MEX (mrt_prof.c) and per part of the call
s = {};
try
    fC('__ipc_prof__');               % clears the part times
    fC('__ipc_fprof__', true);        % clears and starts the function times
catch
    s = {'profile: this MEX has no per-function timing (build it again)'};
    return;
end
durum = rng;
for v = 1:numel(girdiler)
    arg = girdiler{v};
    y = cell(1, nout);
    for r = 1:tekrar
        try
            [y{:}] = fC(arg{:});
        catch
        end
    end
end
rng(durum);
F = fC('__ipc_fprof__');
fC('__ipc_fprof__', false);
P = fC('__ipc_prof__');
if P.calls == 0
    return;
end
fs = sum([F.sure_us]);
s{end + 1} = sprintf(['profile: %d MEX calls, %.3g ms in all: input %.3g ms, code %.3g ms ' ...
    '(MATLAB functions %.3g ms, the rest %.3g ms), random stream %.3g ms, output %.3g ms'], ...
    P.calls, P.total_us / 1e3, P.in_us / 1e3, P.run_us / 1e3, fs / 1e3, ...
    max(0, P.run_us - fs) / 1e3, P.rng_us / 1e3, P.out_us / 1e3);
s{end + 1} = sprintf('  %-22s %10s %10s %6s %10s', 'function', 'calls', 'ms', '%code', 'us/call');
for i = 1:min(numel(F), 30)
    s{end + 1} = sprintf('  %-22s %10d %10.3f %5.1f%% %10.3f', F(i).ad, F(i).sayi, ...
        F(i).sure_us / 1e3, 100 * F(i).sure_us / max(P.run_us, eps), ...
        F(i).sure_us / max(F(i).sayi, 1)); %#ok<AGROW>
end
if numel(F) > 30
    s{end + 1} = sprintf('  (%d more functions, %.3f ms)', numel(F) - 30, ...
        sum([F(31:end).sure_us]) / 1e3);
end
s{end + 1} = sprintf('  %-22s %10s %10.3f %5.1f%%', '(the rest: inline code)', '', ...
    max(0, P.run_us - fs) / 1e3, 100 * max(0, P.run_us - fs) / max(P.run_us, eps));
end

function uyumGeri(m)
if ~isempty(m)
    ctrl_uyum(m);
end
end

function [y, e, t] = cagir(f, arg, nout, tekrar, durum)
y = cell(1, nout);
e = [];
t = NaN;
try
    rng(durum);
    tic;
    for r = 1:tekrar
        if r > 1, rng(durum); end
        [y{:}] = f(arg{:});
    end
    t = toc / tekrar;
catch err
    e = err;
end
end

function s = hataAdi(e)
if isempty(e)
    s = 'none';
else
    s = e.identifier;
end
end

function f = kiyas(a, b, yol, f)
if ~strcmp(class(a), class(b))
    f.fark{end + 1} = sprintf('%s: class %s vs %s', yol, class(a), class(b));
    return;
end
if ~isequal(size(a), size(b))
    f.fark{end + 1} = sprintf('%s: size %s vs %s', yol, mat2str(size(a)), mat2str(size(b)));
    return;
end
if isstruct(a)
    fa = fieldnames(a);
    if ~isequal(fa, fieldnames(b))
        f.fark{end + 1} = sprintf('%s: field names differ', yol);
        return;
    end
    for i = 1:numel(a)
        for j = 1:numel(fa)
            f = kiyas(a(i).(fa{j}), b(i).(fa{j}), sprintf('%s(%d).%s', yol, i, fa{j}), f);
        end
    end
elseif iscell(a)
    for i = 1:numel(a)
        f = kiyas(a{i}, b{i}, sprintf('%s{%d}', yol, i), f);
    end
elseif isnumeric(a) || islogical(a) || ischar(a)
    if issparse(a) ~= issparse(b)
        f.fark{end + 1} = sprintf('%s: sparse vs full', yol);
        return;
    end
    if isreal(a) ~= isreal(b)
        f.fark{end + 1} = sprintf('%s: real vs complex', yol);
    end
    a = full(a(:));
    b = full(b(:));
    if isfloat(a)
        f = kiyasSayi(real(a), real(b), yol, f);
        if ~isreal(a) || ~isreal(b)
            f = kiyasSayi(imag(a), imag(b), [yol ' (imag)'], f);
        end
    elseif ~isequal(a, b)
        f.fark{end + 1} = sprintf('%s: %d elements differ', yol, nnz(a ~= b));
    end
elseif ~isequal(a, b)
    f.fark{end + 1} = sprintf('%s: values differ (%s)', yol, class(a));
end
end

function f = kiyasSayi(a, b, yol, f)
na = isnan(a);
if ~isequal(na, isnan(b))
    f.fark{end + 1} = sprintf('%s: NaN positions differ', yol);
    return;
end
ia = isinf(a);
if ~isequal(ia, isinf(b)) || ~isequal(a(ia), b(ia))
    f.fark{end + 1} = sprintf('%s: Inf positions differ', yol);
    return;
end
m = ~na & ~ia;
a = a(m);
b = b(m);
if isempty(a)
    return;
end
d = abs(a - b);
f.abs = max(f.abs, max(d));
f.rel = max(f.rel, max(d ./ max(abs(a), realmin(class(a)))));
% ulp distance through the ordered integer view of the bits
if isa(a, 'single')
    ia = typecast(a, 'int32'); ib = typecast(b, 'int32');
    ia = double(ia); ib = double(ib);
    ia(ia < 0) = -2^31 - ia(ia < 0); ib(ib < 0) = -2^31 - ib(ib < 0);
else
    ia = typecast(a, 'int64'); ib = typecast(b, 'int64');
    neg = ia < 0; ia(neg) = intmin('int64') - ia(neg);
    neg = ib < 0; ib(neg) = intmin('int64') - ib(neg);
end
f.ulp = max(f.ulp, double(max(abs(ia - ib))));
end
