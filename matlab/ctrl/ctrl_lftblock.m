function s = ctrl_lftblock(type, id, value, Ts)
%CTRL_LFTBLOCK  ctrl_mex data of a lone Control Design block.
%
%   s = ctrl_lftblock(type, id, value, Ts)
%
%   type : 1 tunableGain, 2 AnalysisPoint, 3 ultidyn, 4 realp
%   id   : block id (see ctrl_reg)
%   value: current value (ny-by-nu); identity for AnalysisPoint, zeros for
%          ultidyn (nominal value)
%
%   The block is the LFT of M = [0 I; I 0] (inputs [u; w], outputs [y; z])
%   with the block itself: y = w, z = u.

value = full(double(value));   % (Octave: eye() is a special diagonal type)
[ny, nu] = size(value);
D = [zeros(ny, nu), eye(ny); eye(nu), zeros(nu, ny)];
M = struct('cls', 'ss', 'A', zeros(0, 0), 'B', zeros(0, nu + ny), ...
    'C', zeros(ny + nu, 0), 'D', D, 'E', [], 'Ts', Ts);
blk = struct('type', type, 'id', id, 'ny', ny, 'nu', nu, 'value', value, 'offset', []);
if type == 3
    cls = 'uss';
    kind = 1;
else
    cls = 'genss';
    kind = 2;
end
s = struct('cls', cls, 'M', M, 'blk', {blk}, 'occ', 1, 'kind', kind);
end
