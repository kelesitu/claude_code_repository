function o = ip_ref_apply(op, args, nout)
%IP_REF_APPLY  Apply a named operation to inputs; returns a 1-by-nout cell.
%
%   Special operation names (everything else goes through feval):
%     'index'     {sys, i, j}            -> sys(i, j)
%     'setnames'  {sys, in, out}         -> sys with InputName/OutputName
%                                           set ([] leaves a name as is)
%     'getprop'   {obj, name}            -> obj.(name)
%     'nominal'   {usys}                 -> usys.NominalValue
%     'setgain'   {T, blk, value}        -> T.Blocks.(blk).Gain.Value = value
%     'setgainK'  {K, value}             -> K.Gain.Value = value
%     'minreal'   {sys, ...}             -> minreal(sys, ...) without display
%     'transpose' {sys}                  -> sys.'

if nargin < 3
    nout = 1;
end
o = cell(1, nout);
switch op
    case 'index'
        s = args{1};
        o{1} = s(args{2}, args{3});
    case 'setnames'
        s = args{1};
        if ~isempty(args{2}), s.InputName = args{2}; end
        if ~isempty(args{3}), s.OutputName = args{3}; end
        o{1} = s;
    case 'getprop'
        s = args{1};
        o{1} = s.(args{2});
    case 'nominal'
        s = args{1};
        o{1} = s.NominalValue;
    case 'setgain'
        T = args{1};
        T.Blocks.(args{2}).Gain.Value = args{3};
        o{1} = T;
    case 'setgainK'
        K = args{1};
        K.Gain.Value = args{2};
        o{1} = K;
    case 'minreal'
        sys = args{1}; %#ok<NASGU>
        extra = args(2:end); %#ok<NASGU>
        r = []; %#ok<NASGU>
        evalc('r = minreal(sys, extra{:});');
        o{1} = r;
    case 'transpose'
        o{1} = args{1}.';
    otherwise
        [o{1:nout}] = feval(op, args{:});
end
end
