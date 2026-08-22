function Out = run_three_methods(n,m,p,numSeeds,timeLimit)
clc;
%RUN_THREE_METHODS Run the three MATLAB-only methods on user-chosen instances.
%
%   Out = run_three_methods()
%       Interactive mode: MATLAB asks the user for n, m, p and the number
%       of seeds.
%
%   Out = run_three_methods(n,m,p,numSeeds)
%       Direct mode. Seeds are 1:numSeeds.
%
%   Out = run_three_methods(n,m,p,numSeeds,timeLimit)
%       Also sets the TOTAL wall-clock limit per method, in seconds.
%
% IMPORTANT
% ---------
% * NO CPLEX and NO Python are used by this driver.
% * Integer/MILP models are solved by solve_ilp -> intlinprog.
% * Continuous LP models are solved by solve_lp -> linprog.
% * n, m, p and numSeeds are NEVER restricted to a predefined grid.
% * The exact same generated instance is passed to all three methods.
% * NO results are written to disk. Everything remains in MATLAB memory.
%
% Required files in the SAME folder:
%   generate_test_problem.m
%   proposed_method.m
%   jorge_method.m
%   boland_method.m
%   solve_ilp.m
%   solve_lp.m
%
% Examples:
%   Out = run_three_methods(10,5,5,20);
%   Out = run_three_methods(30,12,8,10,500);
%
% Returned fields:
%   Out.Raw         detailed results for every seed and method
%   Out.Summary     aggregate statistics by method
%   Out.Comparison  compact ranking of the three methods
%   Out.SeedResults complete in-memory result structures
%   Out.Config      benchmark configuration

    % ================================================================
    % 1. USER INPUT -- NO PREDEFINED INSTANCE SIZES
    % ================================================================
    if nargin < 1 || isempty(n)
        n = ask_integer('Number of structural variables n',2);
    end
    if nargin < 2 || isempty(m)
        m = ask_integer('Number of resource constraints m',1);
    end
    if nargin < 3 || isempty(p)
        p = ask_integer('Number of MOILP criteria p',2);
    end
    if nargin < 4 || isempty(numSeeds)
        numSeeds = ask_integer('Number of seeds',1);
    end
    if nargin < 5 || isempty(timeLimit)
        timeLimit = 500;
    end

    validateattributes(n,{'numeric'},{'scalar','integer','>=',2},mfilename,'n');
    validateattributes(m,{'numeric'},{'scalar','integer','>=',1},mfilename,'m');
    validateattributes(p,{'numeric'},{'scalar','integer','>=',2},mfilename,'p');
    validateattributes(numSeeds,{'numeric'},{'scalar','integer','>=',1},mfilename,'numSeeds');
    validateattributes(timeLimit,{'numeric'},{'scalar','real','finite','positive'},mfilename,'timeLimit');

    seeds = 1:numSeeds;

    % ================================================================
    % 2. PROGRAM FOLDER AND REQUIRED FILES
    % ================================================================
    root = fileparts(mfilename('fullpath'));
    addpath(root);
    assert_required_files(root);

    % This driver deliberately calls the three methods directly.

    % ================================================================
    % 3. METHOD OPTIONS
    % ================================================================
    opts = struct();
    opts.time_limit = timeLimit;
    opts.integrality_tol = 1e-6;
    opts.feasibility_tol = 1e-7;
    opts.objective_tol = 1e-7;
    opts.efficiency_tol = 1e-8;
    opts.max_iterations = 10000;

    Config = struct();
    Config.n = n;
    Config.m = m;
    Config.p = p;
    Config.numSeeds = numSeeds;
    Config.seeds = seeds;
    Config.timeLimitPerMethod = timeLimit;
    Config.MILPBackend = 'MATLAB intlinprog';
    Config.LPBackend = 'MATLAB linprog';
    Config.ResultsStorage = 'In memory only; no files are written';

    fprintf('\n============================================================\n');
    fprintf(' THREE-METHOD MATLAB-ONLY BENCHMARK\n');
    fprintf(' Proposed-GCDS-Wbar | Jorge (2009) | Boland et al. (2017)\n');
    fprintf('============================================================\n');
    fprintf('Structural variables n : %d\n',n);
    fprintf('Resource constraints m : %d\n',m);
    fprintf('MOILP criteria p        : %d\n',p);
    fprintf('Number of seeds         : %d\n',numSeeds);
    fprintf('Seeds                   : %s\n',mat2str(seeds));
    fprintf('Time limit / method     : %.0f s\n',timeLimit);
    fprintf('MILP backend            : MATLAB intlinprog\n');
    fprintf('LP backend              : MATLAB linprog\n');
    fprintf('Result storage          : memory only (no files written)\n');
    fprintf('============================================================\n');

    % ================================================================
    % 4. RUN ALL SEEDS
    % ================================================================
    rows = struct([]);
    SeedResults = cell(numSeeds,1);

    for k = 1:numSeeds
        seed = seeds(k);

        fprintf('\n============================================================\n');
        fprintf(' SEED %d  (%d/%d)\n',seed,k,numSeeds);
        fprintf('============================================================\n');

        % One reproducible instance, shared by all three methods.
        [P,Info] = generate_test_problem('linear',n,m,p,seed);

        fprintf('Instance: %s\n',P.name);
        fprintf('Standard-form variables: %d = %d structural + %d slacks\n', ...
            size(P.Aeq,2),P.structural_n,P.num_slacks);

        fprintf('\nRunning Proposed-GCDS-Wbar ...\n');
        Rprop = safe_method_call(@proposed_method,P,opts,'Proposed-GCDS-Wbar');
        print_result(Rprop);

        fprintf('\nRunning Jorge (2009) ...\n');
        Rj = safe_method_call(@jorge_method,P,opts,'Jorge-2009');
        print_result(Rj);

        fprintf('\nRunning Boland et al. (2017) ...\n');
        Rb = safe_method_call(@boland_method,P,opts,'Boland-2017');
        print_result(Rb);

        seedRows = [ ...
            result_row(seed,P,Rprop); ...
            result_row(seed,P,Rj); ...
            result_row(seed,P,Rb)];

        seedRows = attach_agreement(seedRows,opts.objective_tol);
        seedRows = attach_seed_comparison(seedRows);
        rows = append_struct_rows(rows,seedRows);

        SeedResults{k} = struct( ...
            'Seed',seed, ...
            'P',P, ...
            'Info',Info, ...
            'Proposed',Rprop, ...
            'Jorge',Rj, ...
            'Boland',Rb);

        Tseed = struct2table(seedRows);
        fprintf('\nComparison for seed %d:\n',seed);
        disp(Tseed(:,{'Method','Status','OptimalityVerified','OptimalValue', ...
            'WallTime','SolverTime','Iterations','LP','ILP', ...
            'SolverCalls','EfficiencyTests','Agreement', ...
            'FastestWallTime','FewestILP','FewestSolverCalls'}));
    end

    % ================================================================
    % 5. FINAL IN-MEMORY REPORT
    % ================================================================
    Raw = struct2table(rows);
    Summary = build_summary(Raw);
    Comparison = build_comparison(Summary);

    fprintf('\n============================================================\n');
    fprintf(' BENCHMARK COMPLETED\n');
    fprintf('============================================================\n');
    fprintf('\nAggregate summary:\n');
    disp(Summary);
    fprintf('\nCompact comparison (rank 1 = best):\n');
    disp(Comparison);
    fprintf('No result files were created.\n');
    fprintf('============================================================\n');

    Out = struct();
    Out.Raw = Raw;
    Out.Summary = Summary;
    Out.Comparison = Comparison;
    Out.SeedResults = SeedResults;
    Out.Config = Config;
end

% ========================================================================
% USER INPUT
% ========================================================================
function v = ask_integer(prompt,minValue)
    while true
        v = input(sprintf('%s : ',prompt));
        if isnumeric(v) && isscalar(v) && isfinite(v) && ...
                v == round(v) && v >= minValue
            v = round(v);
            return;
        end
        fprintf('Please enter an integer >= %d.\n',minValue);
    end
end

% ========================================================================
% REQUIRED FILES
% ========================================================================
function assert_required_files(root)
    required = { ...
        'generate_test_problem.m', ...
        'proposed_method.m', ...
        'jorge_method.m', ...
        'boland_method.m', ...
        'solve_ilp.m', ...
        'solve_lp.m'};

    missing = {};
    for i = 1:numel(required)
        if ~isfile(fullfile(root,required{i}))
            missing{end+1} = required{i}; %#ok<AGROW>
        end
    end

    if ~isempty(missing)
        error(['Missing required file(s) in the program folder: %s. ' ...
            'MATLAB function filenames must match their primary function names.'], ...
            strjoin(missing,', '));
    end

    if license('test','Optimization_Toolbox') == 0 || ...
            exist('intlinprog','file') ~= 2 || exist('linprog','file') ~= 2
        error('MATLAB Optimization Toolbox with intlinprog and linprog is required.');
    end
end

% ========================================================================
% SAFE METHOD CALL
% ========================================================================
function R = safe_method_call(fun,P,opts,name)
    try
        R = fun(P,opts);
    catch ME
        R = struct();
        R.method = name;
        R.status = 'matlab_exception';
        R.optimality_verified = false;
        R.f_opt = NaN;
        R.fval = NaN;
        R.x_opt = [];
        R.x = [];
        R.time_sec = NaN;
        R.solver_time_sec = NaN;
        R.iterations = 0;
        R.num_LP = 0;
        R.num_ILP = 0;
        R.num_MIQP = 0;
        R.num_subproblems = 0;
        R.num_efficiency_tests = 0;
        R.feasibility_residual = NaN;
        R.error = ME.message;
    end
end

% ========================================================================
% DISPLAY ONE METHOD RESULT
% ========================================================================
function print_result(R)
    fprintf('  status          : %s\n',field_text(R,'status',''));
    fprintf('  objective       : %.12g\n',field_num(R,'f_opt',field_num(R,'fval',NaN)));
    fprintf('  wall time [s]   : %.6f\n',field_num(R,'time_sec',NaN));
    fprintf('  solver time [s] : %.6f\n',field_num(R,'solver_time_sec',NaN));
    fprintf('  iterations      : %d\n',round(field_num(R,'iterations',0)));
    fprintf('  LP              : %d\n',round(field_num(R,'num_LP',0)));
    fprintf('  ILP             : %d\n',round(field_num(R,'num_ILP',0)));
    fprintf('  solver calls    : %d\n',round(field_num(R,'num_subproblems',0)));

    x = result_point(R);
    if ~isempty(x)
        fprintf('  x*              : %s\n',mat2str(x(:).'));
    end

    msg = field_text(R,'error','');
    if ~isempty(msg)
        fprintf('  message         : %s\n',msg);
    end
end

% ========================================================================
% ONE RAW TABLE ROW
% ========================================================================
function row = result_row(seed,P,R)
    row = struct();
    row.Seed = seed;
    row.nStructural = P.structural_n;
    row.nTotal = size(P.Aeq,2);
    row.m = size(P.Aeq,1);
    row.p = size(P.C,1);
    row.Method = string(field_text(R,'method','unknown'));
    row.Status = string(field_text(R,'status','unknown'));
    row.OptimalityVerified = logical(field_num(R,'optimality_verified',0));
    row.OptimalValue = field_num(R,'f_opt',field_num(R,'fval',NaN));
    row.WallTime = field_num(R,'time_sec',NaN);
    row.SolverTime = field_num(R,'solver_time_sec',NaN);
    row.Iterations = field_num(R,'iterations',0);
    row.LP = field_num(R,'num_LP',0);
    row.ILP = field_num(R,'num_ILP',0);
    row.MIQP = field_num(R,'num_MIQP',0);
    row.SolverCalls = field_num(R,'num_subproblems',row.LP+row.ILP+row.MIQP);
    row.EfficiencyTests = field_num(R,'num_efficiency_tests',0);
    row.OptimalX = string(vector_text(R));
    row.FeasibilityResidual = field_num(R,'feasibility_residual',NaN);
    row.Agreement = "N/A";
    row.FastestWallTime = false;
    row.FewestILP = false;
    row.FewestSolverCalls = false;
    row.Error = string(field_text(R,'error',''));

    % Method-specific counters useful for the article.
    row.Masters = field_num(R,'n_master',NaN);
    row.Witnesses = field_num(R,'n_oracle',NaN);
    row.Certificates = field_num(R,'num_certificates',NaN);

    row.BoundLP = field_num(R,'num_bound_LP',NaN);
    row.InitialILP = field_num(R,'num_initial_ILP',NaN);
    row.FiberILP = field_num(R,'num_fiber_ILP',NaN);
    row.CornerILP = field_num(R,'num_corner_ILP',NaN);

    row.BolandPreprocessLP = field_num(R,'num_preprocess_LP',NaN);
    row.FindLBObjILP = field_num(R,'num_find_lb_obj_ILP',NaN);
    row.FindNDPILP = field_num(R,'num_find_ndp_ILP',NaN);
    row.FindBestILP = field_num(R,'num_find_best_ILP',NaN);
end

% ========================================================================
% CROSS-METHOD AGREEMENT FOR ONE SEED
% ========================================================================
function rows = attach_agreement(rows,tol)
    % Force all extracted data to COLUMN vectors.  rows is intentionally a
    % column struct array; without reshaping, MATLAB can implicitly expand a
    % 1-by-N numeric vector against an N-by-1 logical vector into an N-by-N
    % matrix.
    vals = reshape([rows.OptimalValue],[],1);
    verified = reshape([rows.OptimalityVerified],[],1);
    statusOptimal = arrayfun(@(r) strcmpi(char(r.Status),'optimal'),rows(:));
    ok = verified & isfinite(vals) & statusOptimal;

    if all(ok)
        sameObjective = max(vals)-min(vals) <= tol*(1+max(abs(vals)));
        if sameObjective
            txt = "PASS";
        else
            txt = "FAIL";
        end
    else
        txt = "N/A";
    end

    for i = 1:numel(rows)
        rows(i).Agreement = txt;
    end
end

% ========================================================================
% PER-SEED COMPARISON FLAGS
% ========================================================================
function rows = attach_seed_comparison(rows)
    % Use COLUMN vectors throughout to avoid implicit expansion.  In the
    % previous version, valid was N-by-N while wall/ilp/calls were 1-by-N,
    % which produced out-of-range logical indexing in wall(validWall).
    verified = reshape([rows.OptimalityVerified],[],1);
    statusOptimal = arrayfun(@(r) strcmpi(char(r.Status),'optimal'),rows(:));
    valid = verified & statusOptimal;

    if ~any(valid)
        return;
    end

    wall = reshape([rows.WallTime],[],1);
    ilp = reshape([rows.ILP],[],1);
    calls = reshape([rows.SolverCalls],[],1);

    validWall = valid & isfinite(wall);
    validILP = valid & isfinite(ilp);
    validCalls = valid & isfinite(calls);

    if any(validWall)
        best = min(wall(validWall));
        idx = find(validWall);
        for q = 1:numel(idx)
            i = idx(q);
            rows(i).FastestWallTime = abs(wall(i)-best) <= 1e-12*(1+abs(best));
        end
    end

    if any(validILP)
        best = min(ilp(validILP));
        idx = find(validILP);
        for q = 1:numel(idx)
            i = idx(q);
            rows(i).FewestILP = (ilp(i) == best);
        end
    end

    if any(validCalls)
        best = min(calls(validCalls));
        idx = find(validCalls);
        for q = 1:numel(idx)
            i = idx(q);
            rows(i).FewestSolverCalls = (calls(i) == best);
        end
    end
end

% ========================================================================
% SUMMARY TABLE
% ========================================================================
function S = build_summary(T)
    methods = unique(T.Method,'stable');
    out = struct([]);

    for i = 1:numel(methods)
        idx = T.Method == methods(i);
        success = idx & T.OptimalityVerified & T.Status == "optimal";

        r = struct();
        r.Method = methods(i);
        r.Runs = sum(idx);
        r.OptimalRuns = sum(success);
        r.SuccessRate = sum(success)/sum(idx);
        r.MeanWallTime = mean(T.WallTime(idx),'omitnan');
        r.MedianWallTime = median(T.WallTime(idx),'omitnan');
        r.MaxWallTime = max(T.WallTime(idx),[],'omitnan');
        r.MeanSolverTime = mean(T.SolverTime(idx),'omitnan');
        r.MeanIterations = mean(T.Iterations(idx),'omitnan');
        r.MeanLP = mean(T.LP(idx),'omitnan');
        r.MeanILP = mean(T.ILP(idx),'omitnan');
        r.MeanSolverCalls = mean(T.SolverCalls(idx),'omitnan');
        r.MeanEfficiencyTests = mean(T.EfficiencyTests(idx),'omitnan');
        r.FastestWallTimeSeeds = sum(T.FastestWallTime(idx));
        r.FewestILPSeeds = sum(T.FewestILP(idx));
        r.FewestSolverCallSeeds = sum(T.FewestSolverCalls(idx));

        out = append_struct_rows(out,r);
    end

    S = struct2table(out);
end

% ========================================================================
% COMPACT AGGREGATE COMPARISON
% ========================================================================
function C = build_comparison(S)
    C = S(:,{'Method','OptimalRuns','SuccessRate','MeanWallTime','MeanILP','MeanSolverCalls', ...
        'FastestWallTimeSeeds','FewestILPSeeds','FewestSolverCallSeeds'});

    C.WallTimeRank = rank_ascending(C.MeanWallTime);
    C.ILPRank = rank_ascending(C.MeanILP);
    C.SolverCallsRank = rank_ascending(C.MeanSolverCalls);

    C = C(:,{'Method','OptimalRuns','SuccessRate', ...
        'MeanWallTime','WallTimeRank','MeanILP','ILPRank', ...
        'MeanSolverCalls','SolverCallsRank', ...
        'FastestWallTimeSeeds','FewestILPSeeds','FewestSolverCallSeeds'});
end

function ranks = rank_ascending(values)
    values = double(values(:));
    ranks = nan(size(values));
    finiteMask = isfinite(values);
    if ~any(finiteMask)
        return;
    end

    idx = find(finiteMask);
    [~,order] = sort(values(finiteMask),'ascend');
    ranks(idx(order)) = 1:numel(order);
end

% ========================================================================
% SMALL HELPERS
% ========================================================================
function x = result_point(R)
    x = [];
    names = {'x_opt','x','X_opt','Xopt'};
    for k = 1:numel(names)
        f = names{k};
        if isfield(R,f) && ~isempty(R.(f))
            X = double(R.(f));
            if isvector(X)
                x = X(:);
            else
                x = X(:,1);
            end
            return;
        end
    end
end

function txt = vector_text(R)
    x = result_point(R);
    if isempty(x)
        txt = '[]';
    else
        txt = mat2str(x(:).');
    end
end

function a = append_struct_rows(a,b)
    if isempty(a)
        a = b;
    else
        a = [a;b];
    end
end

function v = field_num(S,f,d)
    if isstruct(S) && isfield(S,f) && ~isempty(S.(f)) && ...
            (isnumeric(S.(f)) || islogical(S.(f)))
        v = double(S.(f)(1));
    else
        v = d;
    end
end

function t = field_text(S,f,d)
    if isstruct(S) && isfield(S,f) && ~isempty(S.(f))
        t = char(string(S.(f)));
    else
        t = d;
    end
end
