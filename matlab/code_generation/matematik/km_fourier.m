function o = km_fourier(x, A, b, a) %#codegen
%KM_FOURIER  Code-generation test: Mathematics > Fourier Analysis and
%   Filtering (fft family, fftshift, nextpow2, filter, filter2, conv,
%   conv2, convn, deconv).
%   x : double row vector (variable length, >= 4)
%   A : double matrix (variable size, at least 3x3)
%   b : filter numerator, double row vector (variable length)
%   a : filter denominator, double row vector (variable length, a(1) ~= 0)

h  = [1 2; -1 3] / 4;            % small 2-D kernel
nx = numel(x);

% --- discrete Fourier transform ----------------------------------------------
X            = fft(x);
o.fft_x      = X;
o.fft_x8     = fft(x, 8);
o.fft_xpad   = fft(x, nx + 3);
o.fft_xtrunc = fft(x, 3);
o.fft_A      = fft(A);
o.fft_A2     = fft(A, [], 2);
o.fft_An     = fft(A, 5, 1);
o.ifft_X     = ifft(X);
o.ifft_sym   = ifft(X, 'symmetric');
o.ifft_n     = ifft(X, 6);
o.fft_cplx   = fft(x + 1i * fliplr(x));
o.fft2_A     = fft2(A);
o.fft2_mn    = fft2(A, 4, 6);
o.ifft2_A    = ifft2(fft2(A));
o.fftn_A     = fftn(A);
o.ifftn_A    = ifftn(fftn(A));
o.fft_prime  = fft([x, 1, 2, 3]);          % length nx + 3
o.fft_7      = fft(1:7);
o.fftshift_x = fftshift(x);
o.ifftshft_x = ifftshift(x);
o.fftshift_A = fftshift(A);
o.fftshift_1 = fftshift(A, 1);
o.nextpow2   = [nextpow2(nx), nextpow2(1000), nextpow2(1024), nextpow2(0.3)];

% --- filtering ---------------------------------------------------------------------
o.filter_x   = filter(b, a, x);
[yf, zf]     = filter(b, a, x);
o.filter_yz  = yf;
o.filter_zf  = zf;
zi           = 0.5 * ones(1, max(numel(a), numel(b)) - 1);
o.filter_zi  = filter(b, a, x, zi);
o.filter_A   = filter(b, a, A);
o.filter_A2  = filter(b, a, A, [], 2);
o.filter_fir = filter([1 1 1] / 3, 1, x);
o.filter2_A  = filter2(h, A);
o.filter2_v  = filter2(h, A, 'valid');
o.filter2_f  = filter2(h, A, 'full');

% --- convolution and deconvolution ------------------------------------------
o.conv_xb    = conv(x, b);
o.conv_same  = conv(x, b, 'same');
o.conv_valid = conv(x, [1 2 1], 'valid');
o.conv_col   = conv(x', b');
o.conv2_A    = conv2(A, h);
o.conv2_same = conv2(A, h, 'same');
o.conv2_val  = conv2(A, h, 'valid');
o.conv2_sep  = conv2([1 2], [1; -1; 2], A);
o.convn_A    = convn(A, h);
o.convn_same = convn(A, h, 'same');
[qd, rd]     = deconv(conv(x, b), b);
o.deconv_q   = qd;
o.deconv_r   = rd;
end
