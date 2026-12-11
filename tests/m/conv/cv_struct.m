function [s, r] = cv_struct(v)
%CV_STRUCT  Converter test: nested struct assignment, dynamic fields.
s = struct();
s.a.b(3) = v;
s.a.c = 'metin';
ad = 'dinamik';
s.(ad) = numel(s.a.b);
s.liste = {};
s.liste{end + 1} = 1;
s.liste{end + 1} = [1 2];
s.v = [];
s.v(end + 1) = 4;
s.v(end + 1) = 5;
r = isfield(s, 'a') + isfield(s, {'a', 'yok'}) * 10;
t = rmfield(s, 'v');
r(end + 1) = numel(fieldnames(t));
u(3).k = 1;
r(end + 1) = numel(u);
r(end + 1) = isempty(u(2).k);
s.a.b(end) = s.a.b(end) * 2;
r(end + 1) = s.a.b(3);
r(end + 1) = s.(ad);
end
