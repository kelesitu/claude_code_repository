function [breaks, coefs, l, k, d] = unmkpp(pp)
%UNMKPP  Supply details about a piecewise polynomial (mrt library).
if ~isstruct(pp) || ~isfield(pp, 'form') || ~strcmp(pp.form, 'pp')
    error('MATLAB:unmkpp:InputNotPPForm', 'The input array does not seem to describe a pp function.');
end
d = pp.dim;
l = pp.pieces;
k = pp.order;
breaks = pp.breaks;
coefs = pp.coefs;
end
