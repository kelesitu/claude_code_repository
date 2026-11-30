function ip_ref_progress(cmd, varargin)
%IP_REF_PROGRESS  Progress messages for ip_ref_run.
%   ip_ref_progress('start', category, verbose)
%   ip_ref_progress('before', id)          (prints id when verbose)
%   ip_ref_progress('after', id, seconds)  (counter every 25 cases and
%                                           every case slower than 5 s)
persistent n t0 cat verbose
if isempty(n)
    n = 0; t0 = tic; cat = ''; verbose = false;
end
switch cmd
    case 'start'
        cat = varargin{1};
        verbose = numel(varargin) > 1 && varargin{2};
        n = 0;
        t0 = tic;
        fprintf('%s: basladi\n', cat);
    case 'before'
        if verbose
            fprintf('   -> %s\n', varargin{1});
        end
    case 'after'
        n = n + 1;
        sec = varargin{2};
        if sec > 5
            fprintf('   yavas durum (%.1f s): %s\n', sec, varargin{1});
        end
        if mod(n, 25) == 0
            fprintf('   %s: %d durum tamam, %.0f s\n', cat, n, toc(t0));
        end
end
end
