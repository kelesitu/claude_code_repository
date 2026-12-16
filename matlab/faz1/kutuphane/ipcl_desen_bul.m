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
    for k = 1:numel(desen)
        desen{k} = lower(desen{k});
    end
end
n = numel(s);
bas = zeros(1, 0);
uz = zeros(1, 0);
i = 1;
while i <= n
    best = 0;
    for k = 1:numel(desen)
        p = desen{k};
        L = numel(p);
        if L > best && L > 0 && i + L - 1 <= n && isequal(s(i:i + L - 1), p(:).')
            best = L;
        end
    end
    if best > 0
        bas(end + 1) = i; %#ok<AGROW>
        uz(end + 1) = best; %#ok<AGROW>
        i = i + best;
    else
        i = i + 1;
    end
end
end
