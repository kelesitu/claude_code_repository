function f = b_localfn(x)
% loop calling a local function on scalars
f = 0;
for i = 1:numel(x)
    f = f + h(x(i), 2);
end
end

function y = h(a, b)
y = a^b / (1 + a^2);
end
