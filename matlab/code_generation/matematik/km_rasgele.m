function o = km_rasgele(seed, n) %#codegen
%KM_RASGELE  Code-generation test: Mathematics > Random Number Generation.
%   seed : nonnegative integer-valued double scalar (< 2^32)
%   n    : integer-valued double scalar >= 3
%   Every block sets the generator itself, so the results do not depend
%   on the state left by earlier calls.

% --- Mersenne twister (default generator) ----------------------------------
rng(seed, 'twister');
o.tw_rand    = rand(1, 5);
o.tw_rand23  = rand(2, 3);
o.tw_randn   = randn(1, 5);
o.tw_randi   = randi(10, 1, 6);
o.tw_randi2  = randi([-5 5], 2, 3);
o.tw_randpm  = randperm(n);
o.tw_randpk  = randperm(n + 5, 3);
o.tw_rand_n  = rand(n);
o.tw_randn_n = randn(n, 2);
o.tw_scalar  = [rand, randn, randi(4)];
rng(seed);
o.tw_seq     = [rand(1, 2), rand(1, 2)];
rng(seed);
o.tw_mixed   = [rand(1, 2), randn(1, 2), rand(1, 2)];

% --- class arguments -------------------------------------------------------
rng(seed, 'twister');
o.tw_single  = rand(1, 3, 'single');
o.tw_snormal = randn(1, 3, 'single');
o.tw_double  = rand(1, 3, 'double');
o.tw_randi32 = randi(100, 1, 4, 'int32');
o.tw_randiu8 = randi([0 255], 1, 4, 'uint8');

% --- legacy generators -----------------------------------------------------
rng(seed, 'v5uniform');
o.v5u_rand   = rand(1, 5);
o.v5u_randi  = randi(10, 1, 4);
rng(seed, 'v5normal');
o.v5n_randn  = randn(1, 5);
rng(seed, 'v4');
o.v4_rand    = rand(1, 5);
o.v4_randn   = randn(1, 5);

% --- default state -----------------------------------------------------------
rng('default');
o.def_rand   = rand(1, 3);
o.def_randn  = randn(1, 3);
rng(0, 'twister');
o.zero_rand  = rand(1, 3);
end
