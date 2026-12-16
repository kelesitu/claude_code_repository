function o = kg_metin(s, v) %#codegen
%KG_METIN  Code-generation test: Language Fundamentals > Data Types >
%   Characters and Strings functions on char vectors and cell arrays of
%   them (count, erase, replace, strip, extract/insert, eraseBetween,
%   replaceBetween, reverse, strlength, strtok, strjust, newline) and the
%   number/text conversions (dec2bin, dec2hex, dec2base, bin2dec, hex2dec,
%   num2hex, hex2num).
%   s : char row vector (variable length, at least 3 characters)
%   v : row vector of nonnegative integer-valued doubles

% --- search and replace -------------------------------------------------------
o.count      = count(s, 'a');
o.count_ic   = count(s, 'A', 'IgnoreCase', true);
o.count_m    = count(s, {'ar', 'e'});
o.erase      = erase(s, ' ');
o.erase_m    = erase(s, {'a', 'm'});
o.replace    = replace(s, 'a', 'AA');
o.replace_m  = replace(s, {'a', 'e'}, {'1', '2'});
o.strip      = strip(s);
o.strip_l    = strip(s, 'left');
o.strip_r    = strip(s, 'right');
o.strip_c    = strip(['xx' s 'xx'], 'x');
o.after_p    = extractAfter(s, 2);
o.before_p   = extractBefore(s, 3);
o.after_t    = extractAfter(['k=' s], '=');
o.before_t   = extractBefore([s '=k'], '=');
o.ins_after  = insertAfter(s, 'a', '_');
o.ins_before = insertBefore(s, 'a', '_');
o.ins_pos    = insertAfter(s, 1, '#');
o.erase_bp   = eraseBetween(s, 2, 3);
o.erase_bt   = eraseBetween(['<' s '>' s '<x>'], '<', '>');
o.erase_bi   = eraseBetween(['<' s '>' s], '<', '>', 'Boundaries', 'inclusive');
o.repl_bp    = replaceBetween(s, 1, 2, 'XY');
o.repl_bt    = replaceBetween(['[' s ']'], '[', ']', 'Q');
o.reverse    = reverse(s);
o.strlength  = strlength(s);
[t, r] = strtok(s);
o.tok        = t;
o.tok_rem    = r;
[t, r] = strtok(s, 'a');
o.tok_a      = t;
o.tok_a_rem  = r;
o.just_r     = strjust([s; fliplr(s)], 'right');
o.just_l     = strjust([s; fliplr(s)], 'left');
o.just_c     = strjust([s; fliplr(s)], 'center');
o.newline    = ['a' newline 'b'];
o.conv       = convertStringsToChars(s);

% --- cell arrays of char vectors ----------------------------------------------
c = {s, 'abc', 'banana'};
o.count_c    = count(c, 'a');
rr = replace(c, 'a', 'o');
o.repl_c1    = rr{1};
o.repl_c3    = rr{3};
o.strlen_c   = strlength(c);
rr = strip({['  ' s], ' b '});
o.strip_c1   = rr{1};
o.strip_c2   = rr{2};

% --- numbers as text --------------------------------------------------------------
o.dec2bin    = dec2bin(v);
o.dec2bin8   = dec2bin(v, 8);
o.dec2hex    = dec2hex(v);
o.dec2hex4   = dec2hex(v, 4);
o.dec2base5  = dec2base(v, 5);
o.dec2base16 = dec2base(v, 16, 4);
o.dec2base36 = dec2base(v, 36);
o.bin2dec    = bin2dec(dec2bin(v));
o.hex2dec    = hex2dec(dec2hex(v));
o.bin2dec_sp = bin2dec('1 01');
o.hex2dec_c  = hex2dec({'ff', '1A', '7FFFFFFF'});
o.num2hex    = num2hex([v, -0.5, pi, -Inf, NaN]);
o.num2hex_s  = num2hex(single(v));
o.hex2num    = hex2num(num2hex([v, pi]));
o.hex2num_sh = hex2num('400');
o.endsw      = endsWith(s, {'a', ' '});
o.endsw_ic   = endsWith(upper(s), 'A', 'IgnoreCase', true);
o.startsw    = startsWith({s, 'abc'}, {'ab', '  '});
o.prop_alpha = isstrprop(s, 'alpha');
o.prop_digit = isstrprop(s, 'digit');
o.prop_ws    = isstrprop(s, 'wspace');
o.prop_upper = isstrprop(s, 'upper');
o.prop_cell  = isstrprop({s, 'A1 '}, 'alphanum');
o.isstr      = [isstring(s), isstring({s})];
end
