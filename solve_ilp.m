function S = solve_ilp(f,intcon,A,b,Aeq,beq,lb,ub,sense,timeLimit)
%SOLVE_ILP Common exact MILP backend based only on MATLAB INTLINPROG.
%
%   S = solve_ilp(f,intcon,A,b,Aeq,beq,lb,ub,sense,timeLimit)
%
% All models are solved with zero absolute and relative MIP gaps.  A result
% is declared optimal ONLY when INTLINPROG returns exitflag = 1.
%
% sense : 'min' or 'max'.
%
% Returned fields:
%   status, is_optimal, is_infeasible, x, objective, time, nodes,
%   exitflag, message, relative_gap, absolute_gap.

    if nargin < 10 || isempty(timeLimit), timeLimit = 500; end
    if nargin < 9  || isempty(sense), sense = 'min'; end

    f = double(f(:));
    n = numel(f);
    intcon = unique(double(intcon(:).'));

    if isempty(A), A = sparse(0,n); b = zeros(0,1); end
    if isempty(Aeq), Aeq = sparse(0,n); beq = zeros(0,1); end
    if isempty(lb), lb = -inf(n,1); end
    if isempty(ub), ub =  inf(n,1); end

    A = sparse(double(A));   b = double(b(:));
    Aeq = sparse(double(Aeq)); beq = double(beq(:));
    lb = double(lb(:)); ub = double(ub(:));

    if size(A,2) ~= n || size(Aeq,2) ~= n
        error('solve_ilp:DimensionMismatch','A/Aeq must have %d columns.',n);
    end
    if numel(b) ~= size(A,1) || numel(beq) ~= size(Aeq,1)
        error('solve_ilp:DimensionMismatch','b/beq dimensions are inconsistent.');
    end
    if numel(lb) ~= n || numel(ub) ~= n
        error('solve_ilp:DimensionMismatch','lb/ub must have %d entries.',n);
    end
    if any(intcon < 1) || any(intcon > n) || any(abs(intcon-round(intcon))>0)
        error('solve_ilp:BadIntcon','intcon contains invalid indices.');
    end
    if any(lb > ub)
        error('solve_ilp:BadBounds','At least one lower bound exceeds its upper bound.');
    end

    sense = lower(char(string(sense)));
    switch sense
        case 'min'
            fsolve = f;
            signObj = 1;
        case 'max'
            fsolve = -f;
            signObj = -1;
        otherwise
            error('solve_ilp:BadSense','sense must be ''min'' or ''max''.');
    end

    timeLimit = max(0.01,double(timeLimit));
    options = optimoptions('intlinprog', ...
        'Display','off', ...
        'MaxTime',timeLimit, ...
        'AbsoluteGapTolerance',0, ...
        'RelativeGapTolerance',0);

    t = tic;
    try
        [x,fval,exitflag,output] = intlinprog( ...
            fsolve,intcon,A,b,Aeq,beq,lb,ub,options);
        elapsed = toc(t);
    catch ME
        elapsed = toc(t);
        S = blank_result();
        S.status = 'matlab_solver_error';
        S.time = elapsed;
        S.message = ME.message;
        return;
    end

    S = blank_result();
    S.time = elapsed;
    S.exitflag = double(exitflag);
    if isempty(x), S.x = []; else, S.x = double(x(:)); end
    if ~isempty(fval) && isfinite(double(fval))
        S.objective = signObj*double(fval);
    end

    if isstruct(output)
        if isfield(output,'message') && ~isempty(output.message)
            S.message = char(string(output.message));
        end
        if isfield(output,'numnodes') && ~isempty(output.numnodes)
            S.nodes = double(output.numnodes);
        end
        if isfield(output,'relativegap') && ~isempty(output.relativegap)
            S.relative_gap = double(output.relativegap);
        end
        if isfield(output,'absolutegap') && ~isempty(output.absolutegap)
            S.absolute_gap = double(output.absolutegap);
        end
    end

    switch exitflag
        case 1
            S.status = 'optimal';
            S.is_optimal = true;
        case -2
            S.status = 'infeasible';
            S.is_infeasible = true;
        case -3
            S.status = 'unbounded';
        case 0
            if contains(lower(S.message),'time')
                S.status = 'time_limit';
            else
                S.status = 'solver_limit';
            end
        case 2
            % A feasible point can be returned without an exact proof.
            % It must never be reported as an exact optimum in this study.
            S.status = 'feasible_not_proven_optimal';
        otherwise
            S.status = sprintf('exitflag_%d',round(exitflag));
    end
end

function S = blank_result()
    S = struct('status','unknown','is_optimal',false,'is_infeasible',false, ...
        'x',[],'objective',NaN,'time',NaN,'nodes',NaN,'exitflag',NaN, ...
        'message','','relative_gap',NaN,'absolute_gap',NaN);
end
