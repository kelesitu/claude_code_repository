function c = ip_ref_eval(id, op, args, nout)
%IP_REF_EVAL  Run one reference case and store inputs/outputs as plain data.
%
%   c = ip_ref_eval(id, op, args)
%   c = ip_ref_eval(id, op, args, nout)
%
%   id   : unique case name, e.g. 'arith/plus/ss-tf/1'
%   op   : operation name understood by ip_ref_apply (usually the MATLAB
%          function name, e.g. 'feedback')
%   args : cell array of inputs (MATLAB values or objects)
%   nout : number of outputs to collect (default 1)
%
%   Fields of c:
%     ok       true if MATLAB ran the operation without error
%     out      packed output (nout==1) or packed cell of outputs
%     errid, errmsg   MATLAB error when ok is false (reference behaviour)
%     warn, warnid    last warning issued by the operation (if any)
%     harness, harnessmsg   true if packing failed (a bug in these
%                           scripts, not MATLAB behaviour)
%     sec      seconds spent on this case (operation + packing)
%
%   When a hook is set (ip_ref_hook, used by the N4 verification), the
%   inputs and outputs are not packed; the hook receives them instead.

if nargin < 4
    nout = 1;
end
t0 = tic;
c = struct('id', id, 'op', op, 'nout', nout, 'args', {{}}, 'ok', false, ...
    'out', [], 'errid', '', 'errmsg', '', 'warn', '', 'warnid', '', ...
    'harness', false, 'harnessmsg', '', 'sec', 0);
ip_ref_progress('before', id);
hook = ip_ref_hook();
if ~isempty(hook)
    % N4 mode: run the operation, hand the result to the hook, no packing
    t1 = tic;
    try
        o = ip_ref_apply(op, args, nout);
        c.ok = true;
        err = [];
    catch err
        o = {};
        c.errid = err.identifier;
        c.errmsg = err.message;
    end
    tm = toc(t1);
    hook(id, op, args, nout, c.ok, o, err, tm);
    c.sec = toc(t0);
    ip_ref_progress('after', id, c.sec);
    return;
end

try
    a = cell(1, numel(args));
    for i = 1:numel(args)
        a{i} = ip_ref_pack(args{i}, 0, true);
    end
    c.args = a;
catch err
    c.harness = true;
    c.harnessmsg = ['pack args: ' err.message];
end

lastwarn('');
try
    o = ip_ref_apply(op, args, nout);
    c.ok = true;
catch err
    c.errid = err.identifier;
    c.errmsg = err.message;
    c.sec = toc(t0);
    ip_ref_progress('after', id, c.sec);
    return;
end
[c.warn, c.warnid] = lastwarn();

try
    if nout == 1
        c.out = ip_ref_pack(o{1});
    else
        c.out = ip_ref_pack(o);
    end
catch err
    c.harness = true;
    c.harnessmsg = ['pack out: ' err.message];
end
c.sec = toc(t0);
ip_ref_progress('after', id, c.sec);
end
