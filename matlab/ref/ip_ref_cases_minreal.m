function cases = ip_ref_cases_minreal()
%IP_REF_CASES_MINREAL  minreal on ss, tf, zpk (exact and near
%   cancellations, default and explicit tolerances) and sminreal.
rng(606, 'twister');
L = {};

for Ts = [0 0.1]
    tag = sprintf('Ts%g', Ts);
    % ---- ss: uncontrollable / unobservable parts, hidden by a similarity
    for kind = {'unctrb', 'unobsv', 'both', 'minimal'}
        [A, B, C, D] = ip_ref_rabcd(5, 2, 2, Ts);
        switch kind{1}
            case 'unctrb'
                A(4:5, 1:3) = 0; B(4:5, :) = 0;
            case 'unobsv'
                A(1:3, 4:5) = 0; C(:, 4:5) = 0;
            case 'both'
                A(4, [1:3 5]) = 0; B(4, :) = 0;           % state 4 uncontrollable
                A([1:3 4], 5) = 0; C(:, 5) = 0;           % state 5 unobservable
        end
        Tr = randn(5) + 3 * eye(5);
        S = ss(Tr * A / Tr, Tr * B, C / Tr, D, Ts);
        L{end+1} = ip_ref_eval(sprintf('minreal/ss/%s/%s', kind{1}, tag), 'minreal', {S}); %#ok<*AGROW>
        L{end+1} = ip_ref_eval(sprintf('minreal/ss/%s/tol1e-6/%s', kind{1}, tag), 'minreal', {S, 1e-6});
    end
    % near-uncontrollable: coupling of size e
    for e = [1e-3 1e-5 1e-7 1e-9 1e-11]
        [A, B, C, D] = ip_ref_rabcd(4, 1, 1, Ts);
        A(4, 1:3) = 0; B(4) = e;
        S = ss(A, B, C, D, Ts);
        L{end+1} = ip_ref_eval(sprintf('minreal/ss/near_unctrb_%g/%s', e, tag), 'minreal', {S});
        L{end+1} = ip_ref_eval(sprintf('minreal/ss/near_unctrb_%g/tol1e-4/%s', e, tag), 'minreal', {S, 1e-4});
    end

    % ---- tf / zpk: exact and near pole-zero cancellations --------------
    if Ts == 0
        pc = -1; p2 = [-2 -3];
    else
        pc = 0.5; p2 = [0.2 -0.4];
    end
    for e = [0 1e-3 1e-5 1e-7 1e-9 1e-11]
        z = pc + e;
        H = zpk(z, [pc p2], 2, Ts);
        G = tf(H);
        L{end+1} = ip_ref_eval(sprintf('minreal/zpk/near_%g/%s', e, tag), 'minreal', {H});
        L{end+1} = ip_ref_eval(sprintf('minreal/tf/near_%g/%s', e, tag), 'minreal', {G});
        L{end+1} = ip_ref_eval(sprintf('minreal/zpk/near_%g/tol1e-4/%s', e, tag), 'minreal', {H, 1e-4});
        L{end+1} = ip_ref_eval(sprintf('minreal/tf/near_%g/tol1e-4/%s', e, tag), 'minreal', {G, 1e-4});
    end
    % complex pair cancellation
    if Ts == 0
        cp = [-1+2i; -1-2i];
    else
        cp = [0.3+0.4i; 0.3-0.4i];
    end
    H = zpk(cp, [cp; p2(:)], 1.5, Ts);
    L{end+1} = ip_ref_eval(['minreal/zpk/complex_pair/' tag], 'minreal', {H});
    L{end+1} = ip_ref_eval(['minreal/tf/complex_pair/' tag], 'minreal', {tf(H)});
    % MIMO tf with a common factor in some entries
    s = tf('s');
    if Ts ~= 0
        s = tf('z', Ts);
    end
    Gm = [(s - pc) / ((s - pc) * (s - p2(1))), 1 / (s - p2(2)); ...
          2 / (s - p2(1)), (s - p2(2)) / ((s - p2(2)) * (s - pc))];
    L{end+1} = ip_ref_eval(['minreal/tf/mimo/' tag], 'minreal', {Gm});
    L{end+1} = ip_ref_eval(['minreal/zpk/mimo/' tag], 'minreal', {zpk(Gm)});
    L{end+1} = ip_ref_eval(['minreal/ss/from_mimo_tf/' tag], 'minreal', {ss(Gm)});
    % nothing to cancel
    L{end+1} = ip_ref_eval(['minreal/tf/minimal/' tag], 'minreal', {ip_ref_rtf(1, 1, 3, Ts)});
    L{end+1} = ip_ref_eval(['minreal/zpk/minimal/' tag], 'minreal', {ip_ref_rzpk(1, 1, 3, 2, Ts)});

    % ---- sminreal: structurally disconnected states ---------------------
    [A, B, C, D] = ip_ref_rabcd(5, 1, 1, Ts);
    A(4:5, 1:3) = 0; B(4:5) = 0;       % states 4,5 not reached from u
    A(1:3, 4:5) = 0;
    L{end+1} = ip_ref_eval(['minreal/sminreal/unreached/' tag], 'sminreal', {ss(A, B, C, D, Ts)});
    [A, B, C, D] = ip_ref_rabcd(5, 1, 1, Ts);
    A(1:3, 4:5) = 0; C(4:5) = 0;
    A(4:5, 1:3) = 0;
    L{end+1} = ip_ref_eval(['minreal/sminreal/unobserved/' tag], 'sminreal', {ss(A, B, C, D, Ts)});
end

cases = [L{:}];
end
