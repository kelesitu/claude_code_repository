function cases = ip_ref_cases_convert()
%IP_REF_CASES_CONVERT  Conversions between ss, tf and zpk, and the data
%   access functions ssdata, tfdata, zpkdata.
rng(202, 'twister');
L = {};

for Ts = [0 0.1]
    L = ip_ref_section(L, sprintf('convert/Ts%g', Ts), @() sec_ts(Ts));
end
L = ip_ref_section(L, 'convert/statics', @sec_statics);
L = ip_ref_section(L, 'convert/data', @sec_data);
cases = [L{:}];
end

function L = sec_ts(Ts)
L = {};
tag = sprintf('Ts%g', Ts);
% SISO tf -> ss / zpk, several degrees, proper and strictly proper
for nd = 1:5
    for strict = [false true]
        for monic = [true false]
            G = ip_ref_rtf(1, 1, nd, Ts, struct('strict', strict, 'monic', monic));
            id = sprintf('convert/tf2ss/siso_n%d_strict%d_monic%d/%s', nd, strict, monic, tag);
            L{end+1} = ip_ref_eval(id, 'ss', {G}); %#ok<*AGROW>
            L{end+1} = ip_ref_eval(strrep(id, 'tf2ss', 'tf2zpk'), 'zpk', {G});
        end
    end
end
% MIMO tf
G = ip_ref_rtf(2, 2, 2, Ts);
L{end+1} = ip_ref_eval(['convert/tf2ss/mimo2x2/' tag], 'ss', {G});
L{end+1} = ip_ref_eval(['convert/tf2zpk/mimo2x2/' tag], 'zpk', {G});
G = ip_ref_rtf(2, 3, 2, Ts, struct('strict', true));
L{end+1} = ip_ref_eval(['convert/tf2ss/mimo2x3/' tag], 'ss', {G});
G = ip_ref_rtf(3, 1, 3, Ts);
L{end+1} = ip_ref_eval(['convert/tf2ss/mimo3x1/' tag], 'ss', {G});
if Ts == 0
    dc = [1 3 2];
    Gc = tf({1, [1 2]; [2 1], 3}, {dc, dc; dc, dc});
else
    dc = [1 -0.5 0.06];
    Gc = tf({1, [1 0.2]; [2 1], 3}, {dc, dc; dc, dc}, Ts);
end
L{end+1} = ip_ref_eval(['convert/tf2ss/commonden2x2/' tag], 'ss', {Gc});
% zpk -> ss / tf
for np = 1:4
    H = ip_ref_rzpk(1, 1, np, max(np - 1, 0), Ts);
    L{end+1} = ip_ref_eval(sprintf('convert/zpk2ss/siso_np%d/%s', np, tag), 'ss', {H});
    L{end+1} = ip_ref_eval(sprintf('convert/zpk2tf/siso_np%d/%s', np, tag), 'tf', {H});
end
H = ip_ref_rzpk(2, 2, 2, 1, Ts);
L{end+1} = ip_ref_eval(['convert/zpk2ss/mimo2x2/' tag], 'ss', {H});
L{end+1} = ip_ref_eval(['convert/zpk2tf/mimo2x2/' tag], 'tf', {H});
% ss -> tf / zpk
dims = [1 1 1; 3 1 1; 4 2 2; 2 1 2; 5 2 1];
for d = 1:size(dims, 1)
    S = ip_ref_rss(dims(d, 1), dims(d, 2), dims(d, 3), Ts);
    id = sprintf('convert/ss2tf/nx%d_ny%d_nu%d/%s', dims(d, :), tag);
    L{end+1} = ip_ref_eval(id, 'tf', {S});
    L{end+1} = ip_ref_eval(strrep(id, 'ss2tf', 'ss2zpk'), 'zpk', {S});
end
% non-minimal ss (uncontrollable and unobservable modes)
[A, B, C, D] = ip_ref_rabcd(4, 1, 1, Ts);
A(3:4, 1:2) = 0; B(3:4) = 0;                 % states 3,4 uncontrollable
S = ss(A, B, C, D, Ts);
L{end+1} = ip_ref_eval(['convert/ss2tf/uncontrollable/' tag], 'tf', {S});
L{end+1} = ip_ref_eval(['convert/ss2zpk/uncontrollable/' tag], 'zpk', {S});
[A, B, C, D] = ip_ref_rabcd(4, 1, 1, Ts);
A(1:2, 3:4) = 0; C(3:4) = 0;                 % states 3,4 unobservable
S = ss(A, B, C, D, Ts);
L{end+1} = ip_ref_eval(['convert/ss2tf/unobservable/' tag], 'tf', {S});
L{end+1} = ip_ref_eval(['convert/ss2zpk/unobservable/' tag], 'zpk', {S});
end

function L = sec_statics()
L = {};
% statics and identities
L{end+1} = ip_ref_eval('convert/static/ss_of_tf', 'ss', {tf(3)});
L{end+1} = ip_ref_eval('convert/static/tf_of_ss', 'tf', {ss(2)});
L{end+1} = ip_ref_eval('convert/static/zpk_of_ss', 'zpk', {ss([1 2; 3 4])});
L{end+1} = ip_ref_eval('convert/identity/ss', 'ss', {ip_ref_rss(3, 2, 1, 0)});
L{end+1} = ip_ref_eval('convert/identity/tf', 'tf', {ip_ref_rtf(1, 2, 2, 0)});
L{end+1} = ip_ref_eval('convert/tf2ss/improper', 'ss', {tf([1 2 3], [1 2])});
L{end+1} = ip_ref_eval('convert/tf2ss/s', 'ss', {tf('s')});
end

function L = sec_data()
L = {};
% data access
S = ip_ref_rss(3, 2, 2, 0);
G = ip_ref_rtf(2, 2, 2, 0);
H = ip_ref_rzpk(2, 1, 3, 1, 0);
g = ip_ref_rtf(1, 1, 3, 0);
h = ip_ref_rzpk(1, 1, 3, 2, 0);
L{end+1} = ip_ref_eval('convert/ssdata/ss', 'ssdata', {S}, 5);
L{end+1} = ip_ref_eval('convert/ssdata/tf', 'ssdata', {g}, 5);
L{end+1} = ip_ref_eval('convert/tfdata/tf', 'tfdata', {G}, 3);
L{end+1} = ip_ref_eval('convert/tfdata/v', 'tfdata', {g, 'v'}, 3);
L{end+1} = ip_ref_eval('convert/tfdata/ss', 'tfdata', {S}, 3);
L{end+1} = ip_ref_eval('convert/zpkdata/zpk', 'zpkdata', {H}, 4);
L{end+1} = ip_ref_eval('convert/zpkdata/v', 'zpkdata', {h, 'v'}, 4);
L{end+1} = ip_ref_eval('convert/zpkdata/ss', 'zpkdata', {S}, 4);
L{end+1} = ip_ref_eval('convert/zpkdata/tf', 'zpkdata', {g, 'v'}, 4);
end
