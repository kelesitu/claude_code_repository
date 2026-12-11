function t = hasdelay(sys)
%HASDELAY  (mrt version) true for a model with time delays.
%
%   Read from the ctrl data of the object: the field delay (ss/tf/zpk) or
%   delay blocks (genss/uss). Part of the Control glue (mrt_ctrlglue.c),
%   where ctrl_eval calls it directly; the function hasdelay of converted
%   code is the Control layer's (ctrl_eval 'hasdelay').

t = false;
if ~isobject(sys)
    return;
end
p = ctrl_odata(sys);
if isfield(p, 'delay')
    d = p.delay;
    t = any(d.Ti(:)) || any(d.To(:)) || any(d.Tio(:)) || ~isempty(d.tau);
elseif isfield(p, 'blk') && ~isempty(p.blk)
    t = any([p.blk.type] == 5);
end
end
