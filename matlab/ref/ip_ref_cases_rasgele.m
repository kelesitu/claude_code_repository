function cases = ip_ref_cases_rasgele()
%IP_REF_CASES_RASGELE  Faz1: random numbers (rng, rand, randn, randi,
%   randperm, RandStream) from known seeds, for every generator type, so
%   that C can reproduce MATLAB's streams exactly. Also the generator
%   State after a known number of draws (how many words each call uses).
L = {};
L = ip_ref_section(L, 'rasgele/uretec', @() sec_uretec());
L = ip_ref_section(L, 'rasgele/twister', @() sec_twister());
L = ip_ref_section(L, 'rasgele/akis', @() sec_akis());
L = ip_ref_section(L, 'rasgele/eski', @() sec_eski());
cases = [L{:}];
end

function L = ev(L, id, args, nout)
if nargin < 4
    nout = 1;
end
L{end + 1} = ip_ref_eval(['rasgele/' id], 'ip_ref_rasgele', args, nout);
end

% ------------------------------------------------------------------------
function L = sec_uretec()
% every rng generator type and seed: state, rand, randn, randi
L = {};
gens = {'twister', 'simdTwister', 'combRecursive', 'multFibonacci', 'philox', ...
    'threefry', 'v4', 'v5uniform', 'v5normal'};
seeds = [0 1 42 12345 4294967295];
for g = 1:numel(gens)
    gen = gens{g};
    for s = seeds
        id = sprintf('uretec/%s/%d/', gen, s);
        L = ev(L, [id 'durum0'], {gen, s, 'durum'}); %#ok<AGROW>
        L = ev(L, [id 'rand'], {gen, s, 'rand', 1, 2000}); %#ok<AGROW>
        n = 3000;
        if strcmp(gen, 'twister') && any(s == [0 1 42])
            n = 20000;
        end
        L = ev(L, [id 'randn'], {gen, s, 'randn', 1, n}); %#ok<AGROW>
        L = ev(L, [id 'randi10'], {gen, s, 'randi', 10, 1, 500}); %#ok<AGROW>
        L = ev(L, [id 'randi_aralik'], {gen, s, 'randi', [-5 5], 1, 500}); %#ok<AGROW>
        L = ev(L, [id 'randperm'], {gen, s, 'randperm', 20}); %#ok<AGROW>
        for k = 1:3
            L = ev(L, sprintf('%sdurum_rand%d', id, k), {gen, s, 'durum', {'rand', 1, k}}); %#ok<AGROW>
            L = ev(L, sprintf('%sdurum_randi%d', id, k), {gen, s, 'durum', {'randi', 10, 1, k}}); %#ok<AGROW>
        end
        K = 1:5;
        if any(strcmp(gen, {'twister', 'simdTwister'})) && any(s == [0 1])
            K = 1:30;
        end
        for k = K
            L = ev(L, sprintf('%sdurum_randn%d', id, k), {gen, s, 'durum', {'randn', 1, k}}); %#ok<AGROW>
        end
    end
end
% rng(seed) without a type, after another type was chosen; rng('default')
L = ev(L, 'uretec/tipsiz_sonra', {'philox', 1, 'durum', {'rng', 5}});
L = ev(L, 'uretec/tipsiz_sonra_rand', {'philox', 1, 'dizi', {'rng', 5}, {'rand', 1, 5}});
L = ev(L, 'uretec/varsayilan', {'varsayilan', [], 'durum'});
L = ev(L, 'uretec/varsayilan_rand', {'varsayilan', [], 'rand', 1, 5});
L = ev(L, 'uretec/rng_kaydet_geri', {'twister', 3, 'dizi', {'rand', 1, 2}, {'rng'}, {'rand', 1, 2}});
L = ev(L, 'uretec/negatif_tohum', {'twister', -1, 'rand'});
L = ev(L, 'uretec/kesir_tohum', {'twister', 1.5, 'rand'});
L = ev(L, 'uretec/buyuk_tohum', {'twister', 2^32, 'rand'});
end

% ------------------------------------------------------------------------
function L = sec_twister()
% the default generator in detail: shapes, randi/randperm algorithms,
% interleaving, consumption
L = {};
for s = [0 7]
    id = sprintf('twister/%d/', s);
    C = {
        'rand23', {'rand', 2, 3}
        'rand3', {'rand', 3}
        'rand232', {'rand', [2 3 2]}
        'rand03', {'rand', 0, 3}
        'randneg', {'rand', -1, 2}
        'rand_bos', {'rand'}
        'rand_double', {'rand', 1, 3, 'double'}
        'rand_like_c', {'rand', 2, 'like', 1i}
        'randn_like_c', {'randn', 2, 'like', 1i}
        'rand_like_r', {'rand', 2, 'like', 1}
        'randn23', {'randn', 2, 3}
        'randi5_23', {'randi', 5, 2, 3}
        'randi5_v', {'randi', 5, [2 3]}
        'randi01', {'randi', [0 1], 1, 200}
        'randi1', {'randi', 1, 1, 5}
        'randi33', {'randi', [3 3], 1, 5}
        'randi_2_31', {'randi', 2^31, 1, 50}
        'randi_2_32', {'randi', 2^32, 1, 50}
        'randi_2_32p1', {'randi', 2^32 + 1, 1, 50}
        'randi_2_40', {'randi', 2^40, 1, 50}
        'randi_2_53', {'randi', 2^53, 1, 50}
        'randi_neg40', {'randi', [-2^40 2^40], 1, 50}
        'randi_1000', {'randi', 1000, 1, 2000}
        'randi_7', {'randi', 7, 1, 2000}
        'randi_kesir', {'randi', 2.5}
        'randi_sifir', {'randi', 0}
        'randperm10', {'randperm', 10}
        'randperm1000', {'randperm', 1000}
        'randperm10_3', {'randperm', 10, 3}
        'randperm1000_5', {'randperm', 1000, 5}
        'randperm1000_600', {'randperm', 1000, 600}
        'randperm0', {'randperm', 0}
        'randperm1', {'randperm', 1}
        'randperm5_5', {'randperm', 5, 5}
        'randperm5_0', {'randperm', 5, 0}
        'randperm5_6', {'randperm', 5, 6}
        };
    for k = 1:size(C, 1)
        L = ev(L, [id C{k, 1}], [{'twister', s}, C{k, 2}]); %#ok<AGROW>
    end
    D = {
        'randi1', {'randi', 1}
        'randi10', {'randi', 10}
        'randi_2_32p1', {'randi', 2^32 + 1}
        'randi_2_53', {'randi', 2^53}
        'randperm10', {'randperm', 10}
        'randperm10_3', {'randperm', 10, 3}
        'randperm1000_5', {'randperm', 1000, 5}
        'rand_like_c', {'rand', 1, 'like', 1i}
        'rand0', {'rand', 0}
        };
    for k = 1:size(D, 1)
        L = ev(L, [id 'durum_' D{k, 1}], {'twister', s, 'durum', D{k, 2}}); %#ok<AGROW>
    end
    L = ev(L, [id 'dizi'], {'twister', s, 'dizi', {'rand'}, {'randn'}, {'rand', 1, 3}, ...
        {'randi', 6}, {'randn', 1, 2}, {'randperm', 4}, {'rand'}}); %#ok<AGROW>
end
end

% ------------------------------------------------------------------------
function L = sec_akis()
% RandStream: types, normal transforms, full precision, antithetic,
% substreams, parallel streams
L = {};
tipler = {'mt19937ar', 'dsfmt19937', 'mrg32k3a', 'mlfg6331_64', 'philox4x32_10', 'threefry4x64_20'};
for t = 1:numel(tipler)
    tip = tipler{t};
    for s = [0 7]
        for nt = {'Ziggurat', 'Polar', 'Inversion'}
            a = {tip, 'Seed', s, 'NormalTransform', nt{1}};
            id = sprintf('akis/%s/%d/%s/', tip, s, nt{1});
            L = ev(L, [id 'durum0'], {'akis', a, 'durum'}); %#ok<AGROW>
            L = ev(L, [id 'rand'], {'akis', a, 'rand', 1, 200}); %#ok<AGROW>
            L = ev(L, [id 'randn'], {'akis', a, 'randn', 1, 2000}); %#ok<AGROW>
            L = ev(L, [id 'durum_randn5'], {'akis', a, 'durum', {'randn', 1, 5}}); %#ok<AGROW>
        end
        id = sprintf('akis/%s/%d/', tip, s);
        L = ev(L, [id 'tam_degil'], {'akis', {tip, 'Seed', s, 'FullPrecision', false}, 'rand', 1, 200}); %#ok<AGROW>
        L = ev(L, [id 'karsit_rand'], {'akis', {tip, 'Seed', s, 'Antithetic', true}, 'rand', 1, 50}); %#ok<AGROW>
        L = ev(L, [id 'karsit_randn'], {'akis', {tip, 'Seed', s, 'Antithetic', true}, 'randn', 1, 50}); %#ok<AGROW>
        L = ev(L, [id 'randi'], {'akis', {tip, 'Seed', s}, 'randi', 10, 1, 200}); %#ok<AGROW>
        L = ev(L, [id 'randperm'], {'akis', {tip, 'Seed', s}, 'randperm', 20}); %#ok<AGROW>
        L = ev(L, [id 'altakis3'], {'akis', {tip, 'Seed', s, 'Altakis', 3}, 'rand', 1, 50}); %#ok<AGROW>
        L = ev(L, [id 'altakis3_durum'], {'akis', {tip, 'Seed', s, 'Altakis', 3}, 'durum'}); %#ok<AGROW>
        L = ev(L, [id 'paralel2'], {'akisc', {tip, 'NumStreams', 4, 'StreamIndices', 2, 'Seed', s}, 'rand', 1, 50}); %#ok<AGROW>
        L = ev(L, [id 'paralel2_durum'], {'akisc', {tip, 'NumStreams', 4, 'StreamIndices', 2, 'Seed', s}, 'durum'}); %#ok<AGROW>
    end
end
end

% ------------------------------------------------------------------------
function L = sec_eski()
% legacy seeding syntax (rand('twister', s), rand('seed', s), ...)
L = {};
E = {
    'twister5', 'eski', {'twister', 5}
    'state5', 'eski', {'state', 5}
    'seed5', 'eski', {'seed', 5}
    'randn_state5', 'eskin', {'state', 5}
    'randn_seed5', 'eskin', {'seed', 5}
    };
for k = 1:size(E, 1)
    L = ev(L, ['eski/' E{k, 1} '/rand'], {E{k, 2}, E{k, 3}, 'rand', 1, 20}); %#ok<AGROW>
    L = ev(L, ['eski/' E{k, 1} '/randn'], {E{k, 2}, E{k, 3}, 'randn', 1, 20}); %#ok<AGROW>
    L = ev(L, ['eski/' E{k, 1} '/durum'], {E{k, 2}, E{k, 3}, 'durum'}); %#ok<AGROW>
end
end
