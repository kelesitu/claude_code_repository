function rep = ip_n0_run(varargin)
%IP_N0_RUN  Faz0 Nesne / N0: toolchain test (build + run + report).
%
%   rep = ip_n0_run()
%   rep = ip_n0_run('Parfor', false)   % skip the parfor test
%   rep = ip_n0_run('Build', false)    % reuse an existing MEX file
%
%   Tests
%     T1  build with -R2018a, OpenMP and -lmwlapack/-lmwblas
%     T2  LAPACK (dgeev) and BLAS (dgemm) results vs MATLAB eig and A*A
%     T3  OpenMP: more than one thread runs, results bitwise identical
%         to the serial path
%     T4  parfor: the serial path inside parfor workers gives bitwise
%         identical results (requires Parallel Computing Toolbox)
%
%   The report is printed and written to matlab/n0/n0_rapor.txt. It holds
%   only versions, compiler, thread counts and pass/fail lines; no user
%   or machine names. Please send that file (or paste its text) back.

opts = struct('Parfor', true, 'Build', true);
for i = 1:2:numel(varargin)
    opts.(varargin{i}) = varargin{i+1};
end

here = fileparts(mfilename('fullpath'));
addpath(here);
rep = struct();
rep.lines = {};
rep.pass = true;

rep = say(rep, '=== Faz0 Nesne / N0 arac zinciri testi ===');
rep = say(rep, sprintf('Tarih        : %s', datestr(now, 'yyyy-mm-dd HH:MM')));
rep = say(rep, sprintf('MATLAB       : %s (R%s)', version, version('-release')));
rep = say(rep, sprintf('Mimari       : %s', computer('arch')));
rep = say(rep, sprintf('Isletim sist.: %s', os_string()));
rep = say(rep, sprintf('Cekirdek     : %d fiziksel, maxNumCompThreads=%d', ...
    feature('numcores'), maxNumCompThreads));
try
    cc = mex.getCompilerConfigurations('C', 'Selected');
    rep = say(rep, sprintf('Derleyici    : %s %s', cc.Name, cc.Version));
catch err
    rep = say(rep, sprintf('Derleyici    : okunamadi (%s)', err.message));
end

% ---- T1: build --------------------------------------------------------
if opts.Build
    try
        ip_n0_build();
        rep = verdict(rep, 'T1 derleme (-R2018a, OpenMP, mwlapack/mwblas)', true, '');
    catch err
        rep = verdict(rep, 'T1 derleme', false, err.message);
        finish(rep, here);
        return;
    end
end
if exist('n0_toolchain_mex', 'file') ~= 3
    rep = verdict(rep, 'T1 MEX dosyasi bulunamadi', false, '');
    finish(rep, here);
    return;
end

% ---- T2: correctness --------------------------------------------------
rng(1, 'twister');
n = 8; K = 64;
A = randn(n);
R0 = n0_toolchain_mex(A, K, 0);
rep = say(rep, sprintf('MEX bilgisi  : _OPENMP=%d, _MSC_VER=%d, ptrdiff_t=%d bayt, interleaved=%d', ...
    R0.omp, R0.msc_ver, R0.ptrdiff_bytes, R0.interleaved));

maxrel = 0; sameorder = true;
for k = 0:K-1
    Ak = A * (1 + k / K);
    e_ref = eig(Ak);
    e_mex = R0.eig(:, k+1);
    d = abs(sortc(e_mex) - sortc(e_ref)) / max(1, norm(Ak, 1));
    maxrel = max(maxrel, max(d));
    if ~isequal(e_mex, e_ref)
        sameorder = false;
    end
end
ok2 = R0.info == 0 && maxrel < 1e-12 && R0.gemm_maxerr < 1e-10 * norm(A, 1)^2;
rep = verdict(rep, 'T2 LAPACK dgeev + BLAS dgemm dogrulugu', ok2, ...
    sprintf('info=%d, eig bagil hata=%.2e, dgemm hata=%.2e', R0.info, maxrel, R0.gemm_maxerr));
rep = say(rep, sprintf('   bilgi: MEX ozdeger sirasi MATLAB eig ile birebir ayni mi: %s', ...
    yesno(sameorder)));

% ---- T3: OpenMP determinism -------------------------------------------
nth = max(2, feature('numcores'));
ok3 = true; used = 0; msg = '';
for rpt = 1:5
    R1 = n0_toolchain_mex(A, K, nth);
    used = max(used, R1.threads_used);
    if ~isequal(R1.eig, R0.eig)
        ok3 = false; msg = 'paralel sonuc seri sonuctan bit duzeyinde farkli';
    end
end
if R0.omp == 0
    ok3 = false; msg = 'OpenMP olmadan derlenmis';
elseif feature('numcores') > 1 && used < 2
    ok3 = false; msg = 'tek is parcacigi calisti';
end
rep = verdict(rep, sprintf('T3 OpenMP (%d is parcacigi istendi, %d calisti), bit duzeyinde ayni sonuc', ...
    nth, used), ok3, msg);

t = tic; for rpt = 1:20, n0_toolchain_mex(A, 4*K, 0); end; ts = toc(t);
t = tic; for rpt = 1:20, n0_toolchain_mex(A, 4*K, nth); end; tp = toc(t);
rep = say(rep, sprintf('   bilgi: seri %.3f s, OpenMP %.3f s, hizlanma %.2fx', ts, tp, ts / tp));

% ---- T4: parfor ---------------------------------------------------------
if opts.Parfor
    havePCT = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
    if ~havePCT
        rep = verdict(rep, 'T4 parfor', false, 'Parallel Computing Toolbox bulunamadi');
    else
        try
            p = gcp('nocreate');
            if isempty(p)
                rep = say(rep, '   parpool baslatiliyor (biraz surebilir)...');
                p = parpool('local', min(4, max(2, feature('numcores'))));
            end
            mexf = which('n0_toolchain_mex');
            addAttachedFiles(p, {mexf});
            NW = 2 * p.NumWorkers;
            E = cell(1, NW);
            parfor w = 1:NW
                Rw = n0_toolchain_mex(A, K, 0);
                E{w} = Rw.eig;
            end
            ok4 = all(cellfun(@(e) isequal(e, R0.eig), E));
            rep = verdict(rep, sprintf('T4 parfor (%d isci, %d cagri), seri yol bit duzeyinde ayni', ...
                p.NumWorkers, NW), ok4, '');
            % informational: OpenMP inside workers (nested parallelism)
            E2 = cell(1, NW);
            parfor w = 1:NW
                Rw = n0_toolchain_mex(A, K, 2);
                E2{w} = Rw.eig;
            end
            rep = say(rep, sprintf('   bilgi: parfor icinde OpenMP=2 ile sonuc ayni mi: %s', ...
                yesno(all(cellfun(@(e) isequal(e, R0.eig), E2)))));
        catch err
            rep = verdict(rep, 'T4 parfor', false, err.message);
        end
    end
end

finish(rep, here);
end

% ======================================================================
function rep = say(rep, s)
fprintf('%s\n', s);
rep.lines{end+1} = s;
end

function rep = verdict(rep, name, ok, detail)
if ok
    s = sprintf('[GECTI ] %s', name);
else
    s = sprintf('[KALDI ] %s', name);
    rep.pass = false;
end
if ~isempty(detail)
    s = sprintf('%s  (%s)', s, detail);
end
rep = say(rep, s);
end

function finish(rep, here)
if rep.pass
    rep = say(rep, 'SONUC: N0 BASARILI');
else
    rep = say(rep, 'SONUC: N0 BASARISIZ - lutfen raporu gonderin');
end
fid = fopen(fullfile(here, 'n0_rapor.txt'), 'w');
if fid > 0
    fprintf(fid, '%s\r\n', rep.lines{:});
    fclose(fid);
    fprintf('Rapor: %s\n', fullfile(here, 'n0_rapor.txt'));
end
end

function e = sortc(e)
% deterministic order: by real part, then imaginary part (rounded)
[~, idx] = sortrows([round(real(e), 10), round(imag(e), 10)]);
e = e(idx);
end

function s = yesno(b)
if b, s = 'evet'; else, s = 'hayir'; end
end

function s = os_string()
s = 'bilinmiyor';
try
    if ispc
        [st, out] = system('ver');
        if st == 0, s = strtrim(out); end
    elseif ismac
        [st, out] = system('sw_vers -productVersion');
        if st == 0, s = ['macOS ' strtrim(out)]; end
    else
        [st, out] = system('uname -sr');
        if st == 0, s = strtrim(out); end
    end
catch
end
end
