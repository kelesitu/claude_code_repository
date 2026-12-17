function out = cv_sinif(n)
%CV_SINIF  Converter test: integer and single arguments of builtins that
%   take values of any class (feval, cellfun, arrayfun, struct functions,
%   deal, strcmp, ischar, error), of size arguments (ones, eye, nan, cell,
%   rand) and of find; the class of each result.
out = {};
a = int32(n);
s = single(n);
t = {};
t{end + 1} = @() feval(@(x) x + 1, a);
t{end + 1} = @() class(feval(@(x) int8(x) * 2, s));
t{end + 1} = @() feval(@plus, int16(n), int16(2));
t{end + 1} = @() feval(@(x, y) class(x), uint16(n), 2);
t{end + 1} = @() cellfun(@(x) x * 2, {a, s}, 'UniformOutput', false);
t{end + 1} = @() arrayfun(@(x) x * 2, [a, a + 1]);
t{end + 1} = @() class(arrayfun(@(x) x * 2, [s, s]));
t{end + 1} = @() struct('a', a, 'b', s);
t{end + 1} = @() setfield(struct('a', 1), 'a', a);
t{end + 1} = @() getfield(struct('a', a), 'a');
t{end + 1} = @() isfield(struct('a', a), 'a');
t{end + 1} = @() fieldnames(struct('a', a));
t{end + 1} = @() class(deal(a));
t{end + 1} = @() cell(a);
t{end + 1} = @() ones(a, 1);
t{end + 1} = @() class(ones(s, 1));
t{end + 1} = @() class(zeros(2, 'int8'));
t{end + 1} = @() eye(a);
t{end + 1} = @() class(nan(s));
t{end + 1} = @() strcmp(a, 'x');
t{end + 1} = @() ischar(a);
t{end + 1} = @() iscellstr({a});
t{end + 1} = @() numel({a, s});
t{end + 1} = @() {a, s};
t{end + 1} = @() [a; int32(2)];
t{end + 1} = @() linspace(s, 2 * s, 3);
t{end + 1} = @() class(linspace(s, 2 * s, 3));
t{end + 1} = @() find([a, 0, a]);
t{end + 1} = @() class(find(single([0, 1])));
t{end + 1} = @() size(rand(a, 2));
t{end + 1} = @() class(rand(s, 1));
t{end + 1} = @() any(a);
t{end + 1} = @() norm(s);
t{end + 1} = @() class(norm(s));
t{end + 1} = @() abs(-a);
t{end + 1} = @() floor(s / 2);
t{end + 1} = @() class(sqrt(s));
t{end + 1} = @() mat2str(a);
t{end + 1} = @() sprintf('%d', a);
t{end + 1} = @() num2str(s);
t{end + 1} = @() isempty(a);
t{end + 1} = @() size(ones(a, 2));
t{end + 1} = @() a:(a + 2);
t{end + 1} = @() class(a:(a + 2));
t{end + 1} = @() int32(1):int32(3);
t{end + 1} = @() mod(a, 3);
t{end + 1} = @() idivide(a, int32(2));
t{end + 1} = @() bitand(uint8(n), uint8(3));
t{end + 1} = @() class(s * 2);
t{end + 1} = @() class(a * 2);
t{end + 1} = @() repmat(a, 1, 2);
t{end + 1} = @() reshape([a, a], 2, 1);
t{end + 1} = @() round(s * 1.3);
t{end + 1} = @() class(round(s * 1.3));
t{end + 1} = @() min(a, int32(2));
t{end + 1} = @() class(max(s, 2));
t{end + 1} = @() cumsum([a, a]);
t{end + 1} = @() isequal(a, n);
t{end + 1} = @() class(getfield(struct('a', s), 'a'));
t{end + 1} = @() validateattributes(a, {'numeric'}, {'positive'});
for k = 1:numel(t)
    try
        if k == numel(t)
            t{k}();
            out{end + 1} = 'ok';
        else
            out{end + 1} = t{k}();
        end
    catch
        out{end + 1} = sprintf('hata%d', k);
    end
end
end
