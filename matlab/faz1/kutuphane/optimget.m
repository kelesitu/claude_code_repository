function v = optimget(o, name, def)
%OPTIMGET  Read an option value, [] or missing gives the default (mrt library).
if nargin < 3
    def = [];
end
v = def;
if isstruct(o)
    f = fieldnames(o);
    for k = 1:numel(f)
        if strcmpi(f{k}, name)
            w = o.(f{k});
            if ~isempty(w)
                v = w;
            end
            return
        end
    end
end
end
