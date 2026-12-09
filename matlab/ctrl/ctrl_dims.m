function [ny, nu] = ctrl_dims(p)
%CTRL_DIMS  Number of outputs and inputs of ctrl_mex data.
if ~isstruct(p)
    [ny, nu] = size(p);
    return;
end
switch p.cls
    case 'ss'
        [ny, nu] = size(p.D);
        if isfield(p, 'delay')          % internal delays: H's last channels
            ny = ny - numel(p.delay.tau);
            nu = nu - numel(p.delay.tau);
        end
    case 'tf'
        [ny, nu] = size(p.num);
    case 'zpk'
        [ny, nu] = size(p.z);
    otherwise   % genss / uss: remove the block channels of M
        b = p.blk(p.occ);
        ny = size(p.M.D, 1) - sum([b.nu]);
        nu = size(p.M.D, 2) - sum([b.ny]);
end
end
