function C = ipcl_conv2(varargin)
%IPCL_CONV2  Two-dimensional convolution (mrt library):
%   conv2(A, B [, shape]) and conv2(u, v, A [, shape]).
%   conv2 is a C builtin of mrt (mrt_conv2.c) with the same steps; it
%   runs this file for the inputs it does not take (complex or other
%   classes, empty or N-D arrays, other shapes).
shape = 'full';
args = varargin;
if ischar(args{end})
    shape = lower(args{end});
    args = args(1:end - 1);
end
if numel(args) == 3
    % separable: columns with u, then rows with v
    C = conv2(conv2(args{3}, args{1}(:), shape), args{2}(:).', shape);
    return;
end
A = args{1};
B = args{2};
[ma, na] = size(A);
[mb, nb] = size(B);
mf = ma + mb - 1;
nf = na + nb - 1;
if ma == 0 || na == 0 || mb == 0 || nb == 0
    mf = max(mf, 0);
    nf = max(nf, 0);
end
F = zeros(mf, nf);
if ~isreal(A) || ~isreal(B)
    F = complex(F);
end
for j = 1:nb
    for i = 1:mb
        bij = B(i, j);
        F(i:i + ma - 1, j:j + na - 1) = F(i:i + ma - 1, j:j + na - 1) + bij * A;
    end
end
if strcmp(shape, 'full')
    C = F;
elseif strcmp(shape, 'same')
    r0 = floor(mb / 2);
    c0 = floor(nb / 2);
    C = F(r0 + 1:r0 + ma, c0 + 1:c0 + na);
elseif strcmp(shape, 'valid')
    mv = max(ma - mb + 1, 0);
    nv = max(na - nb + 1, 0);
    C = F(mb:mb + mv - 1, nb:nb + nv - 1);
    if mv == 0 || nv == 0
        C = zeros(mv, nv);
    end
else
    error('MATLAB:conv2:unknownShapeParameter', 'Unknown shape parameter.');
end
end
