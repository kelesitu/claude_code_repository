function cases = ip_ref_cases_arith()
%IP_REF_CASES_ARITH  Arithmetic, concatenation, indexing and Ts rules.
rng(303, 'twister');
L = {};

for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    % SISO objects of each class
    s1 = ip_ref_rss(2, 1, 1, Ts);
    s2 = ip_ref_rss(3, 1, 1, Ts);
    t1 = ip_ref_rtf(1, 1, 2, Ts);
    t2 = ip_ref_rtf(1, 1, 1, Ts);
    z1 = ip_ref_rzpk(1, 1, 2, 1, Ts);
    z2 = ip_ref_rzpk(1, 1, 3, 2, Ts);
    objs = {s1, s2, t1, t2, z1, z2};
    names = {'ss', 'ss', 'tf', 'tf', 'zpk', 'zpk'};
    pairs = [1 2; 3 4; 5 6; 1 3; 3 1; 1 5; 5 1; 3 5; 5 3];
    for p = 1:size(pairs, 1)
        a = objs{pairs(p, 1)}; b = objs{pairs(p, 2)};
        pn = sprintf('%s-%s', names{pairs(p, 1)}, names{pairs(p, 2)});
        L{end+1} = ip_ref_eval(sprintf('arith/plus/%s/%s', pn, tag), 'plus', {a, b}); %#ok<*AGROW>
        L{end+1} = ip_ref_eval(sprintf('arith/minus/%s/%s', pn, tag), 'minus', {a, b});
        L{end+1} = ip_ref_eval(sprintf('arith/mtimes/%s/%s', pn, tag), 'mtimes', {a, b});
    end
    % with doubles
    for i = [1 3 5]
        a = objs{i}; n = names{i};
        L{end+1} = ip_ref_eval(sprintf('arith/mtimes/double-%s/%s', n, tag), 'mtimes', {2.5, a});
        L{end+1} = ip_ref_eval(sprintf('arith/mtimes/%s-double/%s', n, tag), 'mtimes', {a, -3});
        L{end+1} = ip_ref_eval(sprintf('arith/plus/%s-double/%s', n, tag), 'plus', {a, 1});
        L{end+1} = ip_ref_eval(sprintf('arith/minus/double-%s/%s', n, tag), 'minus', {1, a});
        L{end+1} = ip_ref_eval(sprintf('arith/uminus/%s/%s', n, tag), 'uminus', {a});
        L{end+1} = ip_ref_eval(sprintf('arith/mrdivide/%s-double/%s', n, tag), 'mrdivide', {a, 2});
        for k = [0 1 2 3]
            L{end+1} = ip_ref_eval(sprintf('arith/mpower/%s-%d/%s', n, k, tag), 'mpower', {a, k});
        end
    end
    % biproper objects for inv, negative powers and division
    bs = ip_ref_rss(2, 1, 1, Ts);
    bt = ip_ref_rtf(1, 1, 2, Ts);
    bz = ip_ref_rzpk(1, 1, 2, 2, Ts);
    bobj = {bs, bt, bz};
    bnam = {'ss', 'tf', 'zpk'};
    for i = 1:3
        L{end+1} = ip_ref_eval(sprintf('arith/inv/%s/%s', bnam{i}, tag), 'inv', {bobj{i}});
        L{end+1} = ip_ref_eval(sprintf('arith/mpower/%s-m1/%s', bnam{i}, tag), 'mpower', {bobj{i}, -1});
        L{end+1} = ip_ref_eval(sprintf('arith/mpower/%s-m2/%s', bnam{i}, tag), 'mpower', {bobj{i}, -2});
        L{end+1} = ip_ref_eval(sprintf('arith/mrdivide/%s-%s/%s', names{2*i-1}, bnam{i}, tag), ...
            'mrdivide', {objs{2*i-1}, bobj{i}});
        L{end+1} = ip_ref_eval(sprintf('arith/mldivide/%s-%s/%s', bnam{i}, names{2*i-1}, tag), ...
            'mldivide', {bobj{i}, objs{2*i-1}});
        L{end+1} = ip_ref_eval(sprintf('arith/mrdivide/double-%s/%s', bnam{i}, tag), ...
            'mrdivide', {1, bobj{i}});
    end
    L{end+1} = ip_ref_eval(['arith/inv/ss_strict_err/' tag], 'inv', {ip_ref_rss(2, 1, 1, Ts, struct('D0', true))});

    % MIMO
    S22 = ip_ref_rss(3, 2, 2, Ts);
    S22b = ip_ref_rss(2, 2, 2, Ts);
    S23 = ip_ref_rss(2, 2, 3, Ts);
    S32 = ip_ref_rss(3, 3, 2, Ts);
    T22 = ip_ref_rtf(2, 2, 1, Ts);
    Z22 = ip_ref_rzpk(2, 2, 2, 1, Ts);
    L{end+1} = ip_ref_eval(['arith/plus/ss22-ss22/' tag], 'plus', {S22, S22b});
    L{end+1} = ip_ref_eval(['arith/plus/ss22-tf22/' tag], 'plus', {S22, T22});
    L{end+1} = ip_ref_eval(['arith/plus/tf22-zpk22/' tag], 'plus', {T22, Z22});
    L{end+1} = ip_ref_eval(['arith/mtimes/ss23-ss32/' tag], 'mtimes', {S23, S32});
    L{end+1} = ip_ref_eval(['arith/mtimes/ss32-ss23/' tag], 'mtimes', {S32, S23});
    L{end+1} = ip_ref_eval(['arith/mtimes/tf22-ss23/' tag], 'mtimes', {T22, S23});
    L{end+1} = ip_ref_eval(['arith/mtimes/zpk22-tf22/' tag], 'mtimes', {Z22, T22});
    L{end+1} = ip_ref_eval(['arith/mtimes/matrix-ss23/' tag], 'mtimes', {[1 2; 3 4], S23});
    L{end+1} = ip_ref_eval(['arith/mtimes/ss23-matrix/' tag], 'mtimes', {S23, [1 0; 2 1; 0 3]});
    L{end+1} = ip_ref_eval(['arith/plus/ss22-matrix/' tag], 'plus', {S22, [1 2; 3 4]});
    L{end+1} = ip_ref_eval(['arith/plus/siso-mimo/' tag], 'plus', {s1, S22});
    L{end+1} = ip_ref_eval(['arith/mtimes/siso-mimo/' tag], 'mtimes', {s1, S23});
    L{end+1} = ip_ref_eval(['arith/plus/dim_err/' tag], 'plus', {S22, S23});
    L{end+1} = ip_ref_eval(['arith/mtimes/dim_err/' tag], 'mtimes', {S23, S23});
    Sinv = ss(S22.A, S22.B, S22.C, [2 1; 1 3], Ts);
    L{end+1} = ip_ref_eval(['arith/inv/ss22/' tag], 'inv', {Sinv});
    L{end+1} = ip_ref_eval(['arith/mpower/ss22-2/' tag], 'mpower', {S22, 2});

    % concatenation
    L{end+1} = ip_ref_eval(['arith/horzcat/ss-ss/' tag], 'horzcat', {S22, S23});
    L{end+1} = ip_ref_eval(['arith/vertcat/ss-ss/' tag], 'vertcat', {S23, ip_ref_rss(1, 1, 3, Ts)});
    L{end+1} = ip_ref_eval(['arith/horzcat/tf-ss/' tag], 'horzcat', {t1, s1});
    L{end+1} = ip_ref_eval(['arith/vertcat/ss-zpk/' tag], 'vertcat', {s1, z1});
    L{end+1} = ip_ref_eval(['arith/horzcat/tf-tf/' tag], 'horzcat', {t1, t2});
    L{end+1} = ip_ref_eval(['arith/vertcat/zpk-zpk/' tag], 'vertcat', {z1, z2});
    L{end+1} = ip_ref_eval(['arith/horzcat/three/' tag], 'horzcat', {s1, t1, z1});
    L{end+1} = ip_ref_eval(['arith/horzcat/double/' tag], 'horzcat', {s1, 2});
    L{end+1} = ip_ref_eval(['arith/append/ss-ss/' tag], 'append', {S22, S23});
    L{end+1} = ip_ref_eval(['arith/append/ss-tf-zpk/' tag], 'append', {s1, t1, z1});
    L{end+1} = ip_ref_eval(['arith/append/tf-tf/' tag], 'append', {t1, t2});
    L{end+1} = ip_ref_eval(['arith/blkdiag/ss-ss/' tag], 'blkdiag', {S22, S23});
    L{end+1} = ip_ref_eval(['arith/blkdiag/ss-tf-zpk/' tag], 'blkdiag', {s1, t1, z1});
    L{end+1} = ip_ref_eval(['arith/blkdiag/double/' tag], 'blkdiag', {s1, [1 2]});

    % indexing
    for o = {S23, ip_ref_rtf(2, 3, 2, Ts), ip_ref_rzpk(2, 3, 2, 1, Ts)}
        x = o{1}; n = class(x);
        L{end+1} = ip_ref_eval(sprintf('arith/index/%s_21/%s', n, tag), 'index', {x, 2, 1});
        L{end+1} = ip_ref_eval(sprintf('arith/index/%s_col2/%s', n, tag), 'index', {x, ':', 2});
        L{end+1} = ip_ref_eval(sprintf('arith/index/%s_rows21/%s', n, tag), 'index', {x, [2 1], ':'});
        L{end+1} = ip_ref_eval(sprintf('arith/index/%s_repeat/%s', n, tag), 'index', {x, 1, [1 1 3]});
        L{end+1} = ip_ref_eval(sprintf('arith/index/%s_logical/%s', n, tag), 'index', {x, [true false], [false true true]});
    end
end

% sample-time rules
c1 = ip_ref_rss(2, 1, 1, 0);
d1 = ip_ref_rss(2, 1, 1, 0.1);
d2 = ip_ref_rss(2, 1, 1, 0.2);
u1 = ip_ref_rss(2, 1, 1, -1);
L{end+1} = ip_ref_eval('arith/Ts/cont_plus_disc_err', 'plus', {c1, d1});
L{end+1} = ip_ref_eval('arith/Ts/disc_mismatch_err', 'plus', {d1, d2});
L{end+1} = ip_ref_eval('arith/Ts/unspec_plus_disc', 'plus', {u1, d1});
L{end+1} = ip_ref_eval('arith/Ts/disc_times_unspec', 'mtimes', {d1, u1});
L{end+1} = ip_ref_eval('arith/Ts/cont_plus_unspec_err', 'plus', {c1, u1});
L{end+1} = ip_ref_eval('arith/Ts/static_plus_disc', 'plus', {ss(2), d1});
L{end+1} = ip_ref_eval('arith/Ts/statictf_times_disc', 'mtimes', {tf(3), d1});

cases = [L{:}];
end
