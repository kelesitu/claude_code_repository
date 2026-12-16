function ipcl_konum(p, enaz, enfazla)
%IPCL_KONUM  Numeric position check of the text functions, with MATLAB's
%   errors (mrt library). ipcl_uygula puts the element number in.
if ~(isnumeric(p) && isscalar(p) && isreal(p) && p == fix(p) && p >= max(enaz, 1)) && ~(enaz == 0 && isequal(p, 0))
    error('MATLAB:string:PositionMustBePositiveInteger', 'Numeric position must be a positive integer.');
end
if p > enfazla
    error('MATLAB:string:PositionOutOfRange', 'Numeric value exceeds the number of characters in element 1.');
end
end
