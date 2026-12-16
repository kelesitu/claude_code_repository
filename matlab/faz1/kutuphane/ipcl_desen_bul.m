function [bas, uz] = ipcl_desen_bul(s, desen, ic)
%IPCL_DESEN_BUL  (mrt library helper) Non-overlapping matches of one or more
%   patterns in the character vector s, scanned from left to right; where
%   several patterns match at one position the longest one is taken.
%   desen: char vector or cell array of char vectors; ic: ignore case.
%   bas: start indices, uz: match lengths (row vectors).
if ischar(desen)
    desen = {desen};
end
if nargin > 2 && ic
    s = lower(s);
end
cb = zeros(1, 0);
cl = zeros(1, 0);
for k = 1:numel(desen)
    p = desen{k};
    if nargin > 2 && ic
        p = lower(p);
    end
    L = numel(p);
    if L == 0 || L > numel(s)
        continue;
    end
    idx = strfind(s, reshape(p, 1, L));
    cb = [cb, idx]; %#ok<AGROW>
    cl = [cl, L * ones(1, numel(idx))]; %#ok<AGROW>
end
bas = zeros(1, 0);
uz = zeros(1, 0);
if isempty(cb)
    return;
end
% by position, the longest first at each position
o = sortrows([cb(:), -cl(:)]);
next = 1;
for q = 1:size(o, 1)
    if o(q, 1) >= next
        bas(end + 1) = o(q, 1); %#ok<AGROW>
        uz(end + 1) = -o(q, 2); %#ok<AGROW>
        next = o(q, 1) - o(q, 2);
    end
end
end
