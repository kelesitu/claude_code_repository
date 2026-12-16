function d = hex2dec(s)
%HEX2DEC  Hexadecimal text to decimal number (mrt library).
d = ipcl_taban_oku(s, 16, 'hex2dec', 'IllegalHexadecimal', ...
    'Input to hex2dec should have just 0-9, a-f, or A-F.');
end
