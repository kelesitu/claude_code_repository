function r = ornek_v5uniform(seed) %#codegen
%ORNEK_V5UNIFORM  Code-generation example for the legacy 'v5uniform'
%   generator (swb2712): seeding, rand, randn, randi and randperm.
%   Generate C from it (MATLAB Coder or a MATLAB Function block) and put
%   the .c/.h files next to this file. seed is a uint32-valued scalar.
r = zeros(1, 14);
rng(seed, 'v5uniform');
r(1) = rand(1);
r(2) = randn(1);
r(3) = randi(10);
r(4:5) = randperm(2);
r(6:9) = randperm(8, 4);
r(10:14) = rand(1, 5);
end
