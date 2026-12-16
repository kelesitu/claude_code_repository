function v = odeget(o, name, def)
%ODEGET  Read an ODE option, [] or missing gives the default (mrt library).
if nargin < 3
    def = [];
end
v = optimget(o, name, def);
end
