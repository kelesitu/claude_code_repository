function d = bin2dec(s)
%BIN2DEC  Binary text to decimal number (mrt library).
if ischar(s) && size(s, 2) > 53
    error('MATLAB:bin2dec:InputOutOfRange', 'Binary character vector must be 53 characters or less.');
end
d = ipcl_taban_oku(s, 2, 'bin2dec', 'IllegalBinaryString', ...
    'Binary character vector may consist only of characters 0 and 1');
end
