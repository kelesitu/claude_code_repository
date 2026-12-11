function cases = ip_ref_cases_rasgele2()
%IP_REF_CASES_RASGELE2  Faz1 follow-up of 'rasgele': randperm(n, k) for
%   many n and k on the default generator. ref_rasgele.mat showed two
%   algorithms (k much smaller than n, and k a large part of n); these
%   cases give the output and the generator State (how many words each
%   call uses) so C can take the same path for every n and k.
L = {};
L = ip_ref_section(L, 'rasgele2/randperm', @() sec_randperm());
L = ip_ref_section(L, 'rasgele2/tohum', @() sec_tohum());
cases = [L{:}];
end

function L = ev(L, id, args)
L{end + 1} = ip_ref_eval(['rasgele2/' id], 'ip_ref_rasgele', args, 1);
end

% ------------------------------------------------------------------------
function L = sec_randperm()
L = {};
nk = {};
for n = [2 3 4 5 6 7 8 10 12 16]
    for k = 1:n
        nk{end + 1} = [n k]; %#ok<AGROW>
    end
end
for n = [20 32 50 100]
    for k = unique([1 2 3 4 5 round(n * [0.05 0.1 0.15 0.2 0.25 0.3 0.4 0.5 0.6 0.75 0.9]) n - 1 n])
        if k >= 1
            nk{end + 1} = [n k]; %#ok<AGROW>
        end
    end
end
for k = [1 5 10 20 50 62 63 64 65 100 125 200 250 300 400 500 600 999 1000]
    nk{end + 1} = [1000 k]; %#ok<AGROW>
end
for k = [10 100 1000 5000]
    nk{end + 1} = [100000 k]; %#ok<AGROW>
end
for s = [0 7]
    for j = 1:numel(nk)
        n = nk{j}(1);
        k = nk{j}(2);
        id = sprintf('%d/%d_%d', s, n, k);
        L = ev(L, id, {'twister', s, 'randperm', n, k}); %#ok<AGROW>
        L = ev(L, [id '_durum'], {'twister', s, 'durum', {'randperm', n, k}}); %#ok<AGROW>
    end
end
end

% ------------------------------------------------------------------------
function L = sec_tohum()
L = {};
gens = {'twister', 'simdTwister', 'combRecursive', 'multFibonacci', 'philox', ...
    'threefry', 'v4', 'v5uniform', 'v5normal'};
seeds = [0 1 42 2 3 7 255 256 257 1000 65535 65536 65537 131072 1e6 2^24 2^24 + 1 ...
    2^31 - 1 2^31 2^31 + 1 2^32 - 2 4294967087 4294967088 4294944443 4294944444];
for g = 1:numel(gens)
    for s = seeds
        id = sprintf('%s/%.0f', gens{g}, s);
        L = ev(L, [id '_durum'], {gens{g}, s, 'durum'}); %#ok<AGROW>
        L = ev(L, [id '_rand'], {gens{g}, s, 'rand', 1, 4}); %#ok<AGROW>
        if strcmp(gens{g}, 'multFibonacci') && s <= 42
            L = ev(L, [id '_rand200'], {gens{g}, s, 'rand', 1, 200}); %#ok<AGROW>
            L = ev(L, [id '_randn200'], {gens{g}, s, 'randn', 1, 200}); %#ok<AGROW>
            L = ev(L, [id '_durum_rand3'], {gens{g}, s, 'durum', {'rand', 1, 3}}); %#ok<AGROW>
        end
    end
end
end
