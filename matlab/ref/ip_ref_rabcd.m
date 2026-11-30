function [A, B, C, D] = ip_ref_rabcd(nx, ny, nu, Ts, opt)
%IP_REF_RABCD  Random state-space matrices for reference cases.
%   Continuous (Ts == 0): A is shifted to be stable.
%   Discrete (Ts ~= 0):   A is scaled to spectral radius < 1.
%   opt.D0 = true gives D = 0.
if nargin < 5, opt = struct(); end
if ~isfield(opt, 'D0'), opt.D0 = false; end
A = randn(nx);
if nx > 0
    if Ts == 0
        A = A - (max(real(eig(A))) + 0.3 + rand) * eye(nx);
    else
        A = A / max(abs(eig(A))) * (0.3 + 0.6 * rand);
    end
end
B = randn(nx, nu);
C = randn(ny, nx);
if opt.D0
    D = zeros(ny, nu);
else
    D = randn(ny, nu);
end
end
