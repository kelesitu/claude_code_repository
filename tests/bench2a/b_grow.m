function y = b_grow(x)
% vector grown at the end in a loop
y = [];
for i = 1:numel(x)
    if x(i) > 0
        y(end + 1) = x(i)^2; %#ok<AGROW>
    end
end
end
