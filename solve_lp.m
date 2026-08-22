function S = solve_lp(f,A,b,Aeq,beq,lb,ub,sense,timeLimit)
%SOLVE_LP Common continuous LP backend based only on MATLAB LINPROG.
%
%   S = solve_lp(f,A,b,Aeq,beq,lb,ub,sense,timeLimit)
%
% sense : 'min' or 'max'.  A result is declared optimal only when
% LINPROG returns exitflag = 1.

    if nargin < 9 || isempty(timeLimit), timeLimit = 500; end
    if nargin < 8 || isempty(sense), sense = 'min'; end

    f = double(f(:));
    n = numel(f);
    if isempty(A), A = sparse(0,n); b = zeros(0,1); end
    if isempty(Aeq), Aeq = sparse(0,n); beq = zeros(0,1); end
    if isempty(lb), lb = -inf(n,1); end
    if isempty(ub), ub =  inf(n,1); end

    A = sparse(double(A)); b = double(b(:));
    Aeq = sparse(double(Aeq)); beq = double(beq(:));
    lb = double(lb(:)); ub = double(ub(:));

    if size(A,2)~=n || size(Aeq,2)~=n || numel(b)~=size(A,1) || ...
            numel(beq)~=size(Aeq,1) || numel(lb)~=n || numel(ub)~=n
        error('solve_lp:DimensionMismatch','Inconsistent LP dimensions.');
    end
    if any(lb>ub), error('solve_lp:BadBounds','Invalid variable bounds.'); end

    sense = lower(char(string(sense)));
    switch sense
        case 'min'
            fsolve=f; signObj=1;
        case 'max'
            fsolve=-f; signObj=-1;
        otherwise
            error('solve_lp:BadSense','sense must be ''min'' or ''max''.');
    end

    options = optimoptions('linprog','Display','none','MaxTime',max(0.01,double(timeLimit)));

    t=tic;
    try
        [x,fval,exitflag,output] = linprog(fsolve,A,b,Aeq,beq,lb,ub,options);
        elapsed=toc(t);
    catch ME
        elapsed=toc(t);
        S=blank_result();
        S.status='matlab_solver_error'; S.time=elapsed; S.message=ME.message;
        return;
    end

    S=blank_result();
    S.time=elapsed; S.exitflag=double(exitflag);
    if isempty(x), S.x=[]; else, S.x=double(x(:)); end
    if ~isempty(fval) && isfinite(double(fval)), S.objective=signObj*double(fval); end
    if isstruct(output)
        if isfield(output,'message') && ~isempty(output.message), S.message=char(string(output.message)); end
        if isfield(output,'iterations') && ~isempty(output.iterations), S.iterations=double(output.iterations); end
    end

    switch exitflag
        case 1
            S.status='optimal'; S.is_optimal=true;
        case -2
            S.status='infeasible'; S.is_infeasible=true;
        case -3
            S.status='unbounded';
        case 0
            if contains(lower(S.message),'time'), S.status='time_limit'; else, S.status='solver_limit'; end
        otherwise
            S.status=sprintf('exitflag_%d',round(exitflag));
    end
end

function S=blank_result()
    S=struct('status','unknown','is_optimal',false,'is_infeasible',false, ...
        'x',[],'objective',NaN,'time',NaN,'iterations',NaN,'exitflag',NaN,'message','');
end
