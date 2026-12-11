function [r, id, msg] = cv_hata(k)
%CV_HATA  Converter test: error, MException, assert, warning state.
r = 0;
id = '';
msg = '';
try
    switch k
        case 1
            error('a:b:c', 'deger %d', 5);
        case 2
            error('basit mesaj');
        case 3
            x = [1 2 3];
            r = x(5);
        case 4
            ME = MException('m:x', 'oz %s', 'yazi');
            throw(ME);
        case 5
            error(struct('message', 'yapi', 'identifier', 'y:z'));
        case 6
            assert(false, 'as:id', 'assert %d', 3);
        case 7
            r = ic_hata(2);
        case 8
            error('');
            r = 8;
    end
catch e
    id = e.identifier;
    msg = e.message;
    if k == 3
        msg = 'yerlesik';
        id = 'yerlesik';
    end
end
try
    error('d:e', 'tekrar');
catch e2
    try
        rethrow(e2);
    catch e3
        r = r + numel(e3.message);
    end
end
end

function y = ic_hata(x)
if x > 1
    error('ic:hata', 'ic fonksiyon %d', x);
end
y = x;
end
