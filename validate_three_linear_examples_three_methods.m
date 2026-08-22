function Report = validate_three_linear_examples_three_methods(opts)
%VALIDATE_THREE_LINEAR_EXAMPLES_THREE_METHODS
% Exact deterministic comparison of three methods on three small LINEAR
% optimization-over-the-efficient-set examples:
%
%   1) Jorge (2009), Section 3.4
%   2) Abbas--Chaabane (2006)
%   3) PS2024-L3 (previously studied linear example)
%
% Methods:
%   - proposed_method
%   - jorge_method
%   - boland_method
%
% Every example is independently enumerated in this file. The exhaustive
% reference is independent of the three methods.
%
% Usage:
%   R = validate_three_linear_examples_three_methods();
%
% or:
%   opts = struct();
%   opts.time_limit = 500;
%   opts.throw_on_failure = true;
%   opts.throw_on_failure = true;
%   R = validate_three_linear_examples_three_methods(opts);
%
% Required files in the same MATLAB folder:
%   proposed_method.m
%   jorge_method.m
%   boland_method.m
%   solve_ilp.m
%   solve_lp.m
%
% IMPORTANT:
% The primary function name must match its MATLAB filename. Therefore files
% such as proposed_method(2).m must be renamed to proposed_method.m before
% this driver is executed.

    if nargin < 1 || isempty(opts), opts = struct(); end
    opts = normalize_driver_options(opts);

    root = fileparts(mfilename('fullpath'));
    addpath(root);
    assert_required_files(root);

    methodOpts = opts;
    driverOnly = {'throw_on_failure','verbose'};
    for k = 1:numel(driverOnly)
        if isfield(methodOpts,driverOnly{k})
            methodOpts = rmfield(methodOpts,driverOnly{k});
        end
    end

    Examples = {build_example_1(), build_example_2(), build_example_3()};

    rows = struct([]);
    Details = cell(0,1);
    RefRows = struct([]);
    runIndex = 0;

    fprintf('\n============================================================\n');
    fprintf(' EXACT VALIDATION -- MATLAB INTLINPROG/LINPROG -- THREE METHODS\n');
    fprintf('============================================================\n');
    fprintf('Counting: actual LINPROG/INTLINPROG calls are separated.\n');

    for e = 1:numel(Examples)
        Ex = Examples{e};
        Ref = exact_reference(Ex.P);

        rr = struct();
        rr.Example = string(Ex.label);
        rr.FeasibleCount = Ref.nF;
        rr.EfficientCount = Ref.nE;
        rr.ReferenceObjective = Ref.fopt;
        rr.NumberOptimalEfficient = size(Ref.Xopt,2);
        RefRows = append_struct(RefRows,rr);

        fprintf('\n%s: |X|=%d, |E|=%d, phi*=%.15g\n', ...
            Ex.label,Ref.nF,Ref.nE,Ref.fopt);

        Methods = { ...
            'Proposed-GCDS-Wbar', @proposed_method; ...
            'Jorge (2009)', @jorge_method; ...
            'Boland et al. (2017)', @boland_method};

        for m = 1:size(Methods,1)
            name = Methods{m,1};
            fun = Methods{m,2};
            runIndex = runIndex + 1;

            fprintf('  Running %-27s ... ',name);

            [R,matlabError] = safe_call(fun,Ex.P,methodOpts);
            Details{runIndex,1} = R; %#ok<AGROW>

            Check = check_result(R,Ex.P,Ref,matlabError);
            Metric = metrics(R);

            row = struct();
            row.Example = string(Ex.label);
            row.Method = string(name);
            row.Status = string(Check.status);
            row.Objective = Check.objective;
            row.ReferenceObjective = Ref.fopt;
            row.Iterations = Metric.iterations;
            row.LP = Metric.LP;
            row.ILP = Metric.ILP;
            row.MIQP = Metric.MIQP;
            row.SolverCalls = Metric.calls;
            row.EfficiencyTests = Metric.efftests;
            row.WallTime = Metric.wall;
            row.SolverTime = Metric.solver;
            row.FeasibleCount = Ref.nF;
            row.EfficientCount = Ref.nE;
            row.ReferenceMatch = Check.referenceMatch;
            row.OptimalityVerified = Check.optimalityVerified;
            row.PASS = Check.pass;
            row.Diagnostic = string(Check.diagnostic);
            row.Breakdown = string(method_breakdown(R,name));
            rows = append_struct(rows,row);

            if Check.pass, fprintf('PASS'); else, fprintf('FAIL'); end
            fprintf('  status=%s  phi=%.15g  ILP=%g  LP=%g  calls=%g  wall=%.3g s\n', ...
                Check.status,Check.objective,Metric.ILP,Metric.LP,Metric.calls,Metric.wall);
        end
    end

    Summary = struct2table(rows);
    References = struct2table(RefRows);

    fprintf('\n============================================================\n');
    disp(Summary(:,{'Example','Method','Status','Objective','ReferenceObjective', ...
        'Iterations','LP','ILP','MIQP','SolverCalls','EfficiencyTests', ...
        'WallTime','ReferenceMatch','PASS'}));

    allPassed = all(Summary.PASS);

    if allPassed
        fprintf('VALIDATION PASSED: all three methods match all exhaustive references.\n');
    else
        fprintf('VALIDATION FAILED: inspect Diagnostic and Details.\n');
    end

    fprintf('\nMethod-specific model-count decomposition:\n');
    disp(Summary(:,{'Example','Method','Breakdown'}));

    Report = struct();
    Report.Summary = Summary;
    Report.References = References;
    Report.Details = Details;
    Report.AllPassed = allPassed;
    Report.Options = opts;

    if opts.throw_on_failure && ~allPassed
        error('At least one method/example failed exact validation.');
    end
end

function opts = normalize_driver_options(opts)
    D = struct();
    D.time_limit = 500;
    D.throw_on_failure = false;
    D.verbose = true;
    D.max_level_solutions = 50000;
    D.max_linear_levels = 100000;
    D.max_iterations = 10000;
    D.integrality_tol = 1e-6;
    D.feasibility_tol = 1e-7;
    D.objective_tol = 1e-7;
    D.efficiency_tol = 1e-8;

    f = fieldnames(D);
    for k = 1:numel(f)
        if ~isfield(opts,f{k}) || isempty(opts.(f{k}))
            opts.(f{k}) = D.(f{k});
        end
    end
end

function assert_required_files(root)
    names = {'proposed_method.m','jorge_method.m', ...
        'boland_method.m','solve_ilp.m','solve_lp.m'};
    missing = {};
    for i = 1:numel(names)
        if ~isfile(fullfile(root,names{i}))
            missing{end+1} = names{i}; %#ok<AGROW>
        end
    end
    if ~isempty(missing)
        error('Missing required file(s): %s.',strjoin(missing,', '));
    end
    if license('test','Optimization_Toolbox')==0
        error('Optimization Toolbox is required for intlinprog and linprog.');
    end
end

function Ex = build_example_1()
    P = struct();
    P.name = 'Jorge-2009-Section-3.4';
    P.utility_type = 'linear';
    P.Aeq = sparse([-2 1 1 0 0; 1 0 0 1 0; 0 1 0 0 1]);
    P.beq = [0;3;2];
    P.C = sparse([1 -2 0 0 0; -1 4 0 0 0]);
    P.d = [-1;-2;0;0;0];
    P.alpha = 0;
    P.lb = zeros(5,1);
    P.ub = [3;2;6;3;2];
    Ex = struct('id',1,'label','Example 1 - Jorge (2009), Section 3.4','P',P);
end

function Ex = build_example_2()
    P = struct();
    P.name = 'Abbas-Chaabane-2006';
    P.utility_type = 'linear';
    P.Aeq = sparse([1 1 1 0 0; 2 0 0 1 0; 0 2 0 0 1]);
    P.beq = [7;11;7];
    P.C = sparse([1 2 0 0 0; 3 -2 0 0 0; -1 2 0 0 0]);
    P.d = [-2;-3;0;0;0];
    P.alpha = 0;
    P.lb = zeros(5,1);
    P.ub = [5;3;7;11;7];
    Ex = struct('id',2,'label','Example 2 - Abbas--Chaabane (2006)','P',P);
end

function Ex = build_example_3()
    P = struct();
    P.name = 'PS2024-L3';
    P.utility_type = 'linear';
    P.Aeq = sparse([1 0 1 0 0; 0 1 0 1 0; 1 1 0 0 1]);
    P.beq = [5;7;10];
    P.C = sparse([2 -1 0 0 0; -1 2 0 0 0]);
    P.d = [-1;-3;0;0;0];
    P.alpha = 0;
    P.lb = zeros(5,1);
    P.ub = [5;7;5;7;10];
    Ex = struct('id',3,'label','Example 3 - PS2024-L3, linear','P',P);
end

function Ref = exact_reference(P)
    lb = round(P.lb(:));
    ub = round(P.ub(:));
    n = numel(lb);
    radix = double(ub-lb+1);
    total = prod(radix);

    if total > 2e6
        error('Reference enumeration box is unexpectedly too large (%g points).',total);
    end

    X = zeros(n,0);
    for code = 0:total-1
        q = code;
        x = zeros(n,1);
        for j = 1:n
            x(j) = lb(j) + mod(q,radix(j));
            q = floor(q/radix(j));
        end
        if norm(P.Aeq*x-P.beq,Inf) > 1e-10, continue; end
        X(:,end+1) = x; %#ok<AGROW>
    end

    Y = P.C*X;
    efficient = true(1,size(X,2));
    for a = 1:size(X,2)
        ya = Y(:,a);
        dominatesA = all(Y >= ya,1) & any(Y > ya,1);
        dominatesA(a) = false;
        if any(dominatesA), efficient(a) = false; end
    end

    E = X(:,efficient);
    phiE = P.d(:).'*E + P.alpha;
    fopt = max(phiE);
    optMask = abs(phiE-fopt) <= 1e-10;
    Xopt = E(:,optMask);

    Ref = struct('X',X,'Y',Y,'E',E,'Xopt',Xopt, ...
        'nF',size(X,2),'nE',size(E,2),'fopt',fopt);
end

function [R,err] = safe_call(fun,P,opts)
    err = '';
    try
        R = fun(P,opts);
    catch ME
        err = ME.message;
        R = struct('status','MATLAB_ERROR','error',ME.message, ...
            'x_opt',[],'f_opt',NaN,'optimality_verified',false);
    end
end

function Ck = check_result(R,P,Ref,matlabError)
    Ck = struct();
    Ck.status = char(string(field_any(R,{'status'},'UNKNOWN')));
    Ck.optimalityVerified = logical(field_any(R,{'optimality_verified'},false));

    x = result_point(R);
    f = field_any(R,{'f_opt','fval'},NaN);
    if (~isfinite(f)) && ~isempty(x)
        f = P.d(:).'*x + P.alpha;
    end
    Ck.objective = double(f);

    statusOptimal = strcmpi(Ck.status,'optimal');
    feasible = false;
    efficient = false;
    inOptimalSet = false;

    if ~isempty(x)
        xr = round(double(x(:)));
        intOK = max(abs(double(x(:))-xr)) <= 1e-6;
        feasible = intOK && norm(P.Aeq*xr-P.beq,Inf) <= 1e-7 && ...
            all(xr >= P.lb-1e-7) && all(xr <= P.ub+1e-7);
        if feasible
            efficient = any(all(Ref.E == xr,1));
            inOptimalSet = any(all(Ref.Xopt == xr,1));
        end
    end

    objectiveMatch = isfinite(Ck.objective) && ...
        abs(Ck.objective-Ref.fopt) <= 1e-7*(1+abs(Ref.fopt));

    Ck.referenceMatch = objectiveMatch && inOptimalSet;
    Ck.pass = statusOptimal && Ck.optimalityVerified && feasible && ...
        efficient && objectiveMatch && inOptimalSet && isempty(matlabError);

    bad = {};
    if ~isempty(matlabError), bad{end+1}=['MATLAB: ' matlabError]; end %#ok<AGROW>
    if ~statusOptimal, bad{end+1}='status'; end %#ok<AGROW>
    if ~Ck.optimalityVerified, bad{end+1}='optimality_verified'; end %#ok<AGROW>
    if ~feasible, bad{end+1}='feasibility'; end %#ok<AGROW>
    if ~efficient, bad{end+1}='efficiency'; end %#ok<AGROW>
    if ~objectiveMatch, bad{end+1}='objective'; end %#ok<AGROW>
    if ~inOptimalSet, bad{end+1}='optimal-efficient-set membership'; end %#ok<AGROW>
    Ck.diagnostic = strjoin(bad,', ');
end

function x = result_point(R)
    x = [];
    candidates = {'x_opt','x','X_opt','Xopt'};
    for k = 1:numel(candidates)
        f = candidates{k};
        if isfield(R,f) && ~isempty(R.(f))
            X = double(R.(f));
            if isvector(X), x = X(:); else, x = X(:,1); end
            return;
        end
    end
end

function M = metrics(R)
    M = struct();
    M.iterations = num_field(R,{'iterations'},0);
    M.LP = num_field(R,{'num_LP','n_lp'},0);
    M.ILP = num_field(R,{'num_ILP','n_ilp'},0);
    M.MIQP = num_field(R,{'num_MIQP'},0);

    if isfield(R,'num_solver_calls') && ~isempty(R.num_solver_calls)
        M.calls = double(R.num_solver_calls);
    else
        M.calls = num_field(R,{'num_subproblems','n_subproblems'}, ...
            M.LP+M.ILP+M.MIQP);
    end

    M.efftests = num_field(R,{'num_efficiency_tests','n_efficiency_tests'},0);
    M.wall = num_field(R,{'wall_time','time_sec','cpu_time','cpu'},NaN);
    M.solver = num_field(R,{'solver_time_sec'},NaN);
end

function txt = method_breakdown(R,name)
    switch char(name)
        case 'Proposed-GCDS-Wbar'
            txt = sprintf('master=%g, witness=%g', ...
                num_field(R,{'n_master'},0), ...
                num_field(R,{'num_witness_ILP','n_oracle'},0));
        case 'Jorge (2009)'
            txt = sprintf('boundLP=%g, initialILP=%g, EK=%g, fiber=%g, corner=%g', ...
                num_field(R,{'num_bound_LP','n_bound_lp'},0), ...
                num_field(R,{'num_initial_ILP'},0), ...
                num_field(R,{'num_efficiency_ILP'},0), ...
                num_field(R,{'num_fiber_ILP','n_fiber_milp'},0), ...
                num_field(R,{'num_corner_ILP','n_corner_milp'},0));
        case 'Boland et al. (2017)'
            txt = sprintf('preprocessLP=%g, FindLBObj=%g, FindNDP=%g, FindBest=%g', ...
                num_field(R,{'num_preprocess_LP'},0), ...
                num_field(R,{'num_find_lb_obj_ILP'},0), ...
                num_field(R,{'num_find_ndp_ILP'},0), ...
                num_field(R,{'num_find_best_ILP'},0));
        otherwise
            txt = '';
    end
end

function v = field_any(S,names,dflt)
    v = dflt;
    for k = 1:numel(names)
        if isfield(S,names{k}) && ~isempty(S.(names{k}))
            v = S.(names{k});
            return;
        end
    end
end

function v = num_field(S,names,dflt)
    v = dflt;
    for k = 1:numel(names)
        if isfield(S,names{k}) && ~isempty(S.(names{k})) && ...
                (isnumeric(S.(names{k})) || islogical(S.(names{k})))
            v = double(S.(names{k})(1));
            return;
        end
    end
end

function A = append_struct(A,s)
    if isempty(A), A = s; else, A(end+1) = s; end %#ok<AGROW>
end
