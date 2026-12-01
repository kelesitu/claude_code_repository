function [out, reg] = ctrl_reg(reg, name, obj)
%CTRL_REG  Block registry: block names <-> integer ids for ctrl_mex.
%
%   reg = ctrl_reg()                   new, empty registry
%   [id, reg] = ctrl_reg(reg, name, obj)
%                                      id of block 'name' (registered with
%                                      the MATLAB block object obj on first
%                                      use; obj may be [])
%
%   Blocks with the same name are the same block (MATLAB rule). One
%   registry is shared by all operands of one operation.

if nargin == 0
    out = struct('names', {{}}, 'objs', {{}});
    return;
end
k = find(strcmp(reg.names, name), 1);
if isempty(k)
    reg.names{end+1} = name;
    reg.objs{end+1} = obj;
    k = numel(reg.names);
end
out = k;
end
