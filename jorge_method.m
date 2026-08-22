function Result = jorge_method(P,opts)
%JORGE_METHOD Faithful Jorge (2009) linear algorithm using MATLAB solvers.
%
% LP preprocessing       -> LINPROG
% Every integer/MILP     -> INTLINPROG
% No Python and no CPLEX.
%
% Counting:
%   num_bound_LP       p continuous criterion-bound LPs
%   num_initial_ILP    initial R solve
%   num_efficiency_ILP EK(x_l)
%   num_fiber_ILP      T_l
%   num_corner_ILP     progressively corner-constrained R'_l
%   num_subproblems    num_LP + num_ILP

    if nargin<2 || isempty(opts), opts=struct(); end
    opts=normalize_options(opts);
    tStart=tic;
    Result=empty_result();

    try
        [P,n,p]=validate_problem(P,opts);
    catch ME
        Result.status='input_error'; Result.error=ME.message;
        Result=finalize(Result,tStart); return;
    end

    % ------------------------------------------------------------------
    % Preprocessing: M_i=min C_i*x over the continuous relaxation.
    % ------------------------------------------------------------------
    Mcrit=zeros(p,1);
    for i=1:p
        [remaining,expired]=remaining_budget(opts,tStart);
        if expired, Result.status='time_limit'; Result=finalize(Result,tStart); return; end
        s=solve_lp(P.C(i,:).',P.Aineq,P.bineq,P.Aeq,P.beq,P.lb,P.ub,'min',remaining);
        Result.num_LP=Result.num_LP+1; Result.num_bound_LP=Result.num_bound_LP+1;
        Result.solver_time_sec=Result.solver_time_sec+field_num(s,'time',0);
        if ~s.is_optimal
            Result.status=solver_status('criterion_bound_lp',s); Result.error=field_text(s,'message','');
            Result=finalize(Result,tStart); return;
        end
        Mcrit(i)=s.objective;
    end
    Result.criterion_lower=Mcrit;

    % ------------------------------------------------------------------
    % Step 0: R=max d'*x over F.
    % ------------------------------------------------------------------
    [remaining,expired]=remaining_budget(opts,tStart);
    if expired, Result.status='time_limit'; Result=finalize(Result,tStart); return; end
    R0=solve_ilp(P.d,1:n,P.Aineq,P.bineq,P.Aeq,P.beq,P.lb,P.ub,'max',remaining);
    Result.num_ILP=Result.num_ILP+1; Result.num_initial_ILP=1;
    Result.solver_time_sec=Result.solver_time_sec+field_num(R0,'time',0);

    if R0.is_infeasible
        Result.status='infeasible'; Result=finalize(Result,tStart); return;
    end
    if ~R0.is_optimal
        Result.status=solver_status('initial_relaxation',R0); Result.error=field_text(R0,'message','');
        Result=finalize(Result,tStart); return;
    end
    [xcur,ok,msg,intres]=validated_integer_point(P,R0.x,opts,'initial R solution');
    Result.max_integrality_residual=max(Result.max_integrality_residual,intres);
    if ~ok, Result.status='invalid_initial_solution'; Result.error=msg; Result=finalize(Result,tStart); return; end

    lower=-Inf; upper=Inf; xinc=[];
    Zknown=zeros(0,p);
    efficientVisited=zeros(n,0);
    candidateHistory=zeros(n,0);
    hist=struct('iteration',{},'candidate',{},'candidate_value',{},'theta',{}, ...
        'ek_point',{},'ek_outcome',{},'fiber_point',{},'fiber_outcome',{}, ...
        'fiber_value',{},'lower',{},'upper',{},'next_candidate',{}, ...
        'next_value',{},'stop_reason',{});

    for ell=1:opts.max_iterations
        Result.iterations=ell;
        candidateHistory=append_unique_col(candidateHistory,xcur);
        item=empty_hist();
        item.iteration=ell; item.candidate=xcur; item.candidate_value=utility_value(P,xcur);
        item.lower=lower; item.upper=upper;

        % --------------------------------------------------------------
        % Step 1: EK(x_l).
        % --------------------------------------------------------------
        [remaining,expired]=remaining_budget(opts,tStart);
        if expired, Result.status='time_limit'; hist(end+1)=item; break; end %#ok<AGROW>
        ek=solve_efficiency(P,xcur,remaining,opts.efficiency_tol);
        Result.num_ILP=Result.num_ILP+1; Result.num_efficiency_ILP=Result.num_efficiency_ILP+1;
        Result.num_efficiency_tests=Result.num_efficiency_tests+1;
        Result.solver_time_sec=Result.solver_time_sec+field_num(ek,'time',0);
        if ~ek.is_optimal
            Result.status=solver_status('efficiency',ek); Result.error=field_text(ek,'message','');
            hist(end+1)=item; break; %#ok<AGROW>
        end
        [ok,msg,theta,xhat,intres]=validate_ek_result(P,xcur,ek,opts);
        Result.max_integrality_residual=max(Result.max_integrality_residual,intres);
        if ~ok, Result.status='invalid_efficiency_result'; Result.error=msg; hist(end+1)=item; break; end %#ok<AGROW>
        item.theta=theta;

        if theta<=opts.efficiency_tol
            efficientVisited=append_unique_col(efficientVisited,xcur);
            Result.status='optimal'; Result.x_opt=xcur; Result.X_opt=xcur;
            Result.f_opt=utility_value(P,xcur); Result.optimality_verified=true;
            Result.feasibility_residual=feasibility_residual(P,xcur);
            lower=Result.f_opt; upper=Result.f_opt;
            item.lower=lower; item.upper=upper;
            item.stop_reason='Step 1: current relaxation optimizer is efficient';
            hist(end+1)=item; %#ok<AGROW>
            break;
        end

        upper=utility_value(P,xcur); item.upper=upper;
        item.ek_point=xhat; item.ek_outcome=P.C*xhat;

        % --------------------------------------------------------------
        % Step 2: T_l=max d'*x, Cx=C*xhat.
        % --------------------------------------------------------------
        zhat=P.C*xhat;
        AeqFib=[P.Aeq;P.C]; beqFib=[P.beq;zhat];
        [remaining,expired]=remaining_budget(opts,tStart);
        if expired, Result.status='time_limit'; hist(end+1)=item; break; end %#ok<AGROW>
        fib=solve_ilp(P.d,1:n,P.Aineq,P.bineq,AeqFib,beqFib,P.lb,P.ub,'max',remaining);
        Result.num_ILP=Result.num_ILP+1; Result.num_fiber_ILP=Result.num_fiber_ILP+1;
        Result.solver_time_sec=Result.solver_time_sec+field_num(fib,'time',0);
        if ~fib.is_optimal
            Result.status=solver_status('fiber',fib); Result.error=field_text(fib,'message','');
            hist(end+1)=item; break; %#ok<AGROW>
        end
        [xeff,ok,msg,intres]=validated_integer_point(P,fib.x,opts,'fiber solution');
        Result.max_integrality_residual=max(Result.max_integrality_residual,intres);
        if ~ok, Result.status='invalid_fiber_solution'; Result.error=msg; hist(end+1)=item; break; end %#ok<AGROW>
        zeff=P.C*xeff;
        if norm(zeff-zhat,Inf)>opts.feasibility_tol
            Result.status='invalid_fiber_outcome'; Result.error='Fiber solution has the wrong criterion vector.';
            hist(end+1)=item; break; %#ok<AGROW>
        end

        feff=utility_value(P,xeff);
        efficientVisited=append_unique_col(efficientVisited,xeff);
        Zknown=append_unique_row(Zknown,zeff(:).');
        item.fiber_point=xeff; item.fiber_outcome=zeff; item.fiber_value=feff;
        if isempty(xinc) || feff>lower+opts.objective_tol, lower=feff; xinc=xeff; end
        item.lower=lower;

        if lower>=upper-opts.objective_tol
            Result.status='optimal'; Result.x_opt=xinc; Result.X_opt=xinc; Result.f_opt=lower;
            Result.optimality_verified=true; Result.feasibility_residual=feasibility_residual(P,xinc);
            upper=lower; item.upper=upper; item.stop_reason='Step 2: lower bound equals upper bound';
            hist(end+1)=item; %#ok<AGROW>
            break;
        end

        % --------------------------------------------------------------
        % Step 3: R'_l with exact integer corner disjunctions.
        % --------------------------------------------------------------
        [remaining,expired]=remaining_budget(opts,tStart);
        if expired, Result.status='time_limit'; hist(end+1)=item; break; end %#ok<AGROW>
        corner=solve_corner(P,Zknown,Mcrit,remaining);
        Result.num_ILP=Result.num_ILP+1; Result.num_corner_ILP=Result.num_corner_ILP+1;
        Result.solver_time_sec=Result.solver_time_sec+field_num(corner,'time',0);

        if corner.is_infeasible
            Result.status='optimal'; Result.x_opt=xinc; Result.X_opt=xinc; Result.f_opt=lower;
            Result.optimality_verified=true; Result.feasibility_residual=feasibility_residual(P,xinc);
            item.stop_reason='Step 3: corner relaxation infeasible'; hist(end+1)=item; %#ok<AGROW>
            break;
        end
        if ~corner.is_optimal
            Result.status=solver_status('corner',corner); Result.error=field_text(corner,'message','');
            hist(end+1)=item; break; %#ok<AGROW>
        end
        [xnext,ok,msg,intres]=validated_integer_point(P,corner.x,opts,'corner solution');
        Result.max_integrality_residual=max(Result.max_integrality_residual,intres);
        if ~ok, Result.status='invalid_corner_solution'; Result.error=msg; hist(end+1)=item; break; end %#ok<AGROW>
        [ok,msg]=validate_corner_candidate(P,xnext,Zknown,opts);
        if ~ok, Result.status='invalid_corner_candidate'; Result.error=msg; hist(end+1)=item; break; end %#ok<AGROW>

        fnext=utility_value(P,xnext); item.next_candidate=xnext; item.next_value=fnext;
        if fnext<=lower+opts.objective_tol
            Result.status='optimal'; Result.x_opt=xinc; Result.X_opt=xinc; Result.f_opt=lower;
            Result.optimality_verified=true; Result.feasibility_residual=feasibility_residual(P,xinc);
            item.stop_reason='Step 3: next relaxation cannot improve incumbent'; hist(end+1)=item; %#ok<AGROW>
            break;
        end
        hist(end+1)=item; %#ok<AGROW>
        xcur=xnext;
    end

    if strcmp(Result.status,'not_started')
        Result.status='iteration_limit'; Result.error='Maximum Jorge iterations reached.';
    end
    Result.criterion_lower=Mcrit; Result.known_outcomes=Zknown;
    Result.lower_bound=lower; Result.upper_bound=upper; Result.history=hist;
    Result.candidate_points=candidateHistory; Result.visited_points=efficientVisited;
    Result.num_efficient_visited=size(efficientVisited,2);
    Result=finalize(Result,tStart);
end

% =========================================================================
% EK EFFICIENCY TEST
% =========================================================================
function E=solve_efficiency(P,y,timeLimit,effTol)
    n=numel(P.lb); p=size(P.C,1); N=n+p;
    f=[zeros(n,1);ones(p,1)]; intcon=1:n;
    A=[P.Aineq sparse(size(P.Aineq,1),p)]; b=P.bineq;
    Aeq=[P.Aeq sparse(size(P.Aeq,1),p); P.C -speye(p)];
    beq=[P.beq;P.C*y];
    lb=[P.lb;zeros(p,1)]; ub=[P.ub;inf(p,1)];
    S=solve_ilp(f,intcon,A,b,Aeq,beq,lb,ub,'max',timeLimit);
    E=S; E.theta=S.objective; E.efficient=S.is_optimal && S.objective<=effTol;
    if ~isempty(S.x), E.x=S.x(1:n); else, E.x=[]; end
end

% =========================================================================
% CORNER-CONSTRAINED R'_l
% =========================================================================
function S=solve_corner(P,Zknown,M,timeLimit)
    n=numel(P.lb); p=size(P.C,1); L=size(Zknown,1); nb=L*p; N=n+nb;
    A=[P.Aineq sparse(size(P.Aineq,1),nb)]; b=P.bineq;
    Aeq=[P.Aeq sparse(size(P.Aeq,1),nb)]; beq=P.beq;
    lb=[P.lb;zeros(nb,1)]; ub=[P.ub;ones(nb,1)]; intcon=1:N;
    f=[P.d(:);zeros(nb,1)];

    for s=1:L
        idx=n+(s-1)*p+(1:p);
        rows=sparse(p,N); rhs=-M;
        zold=Zknown(s,:).';
        for i=1:p
            rows(i,1:n)=-P.C(i,:);
            rows(i,idx(i))=zold(i)+1-M(i);
        end
        A=[A;rows]; b=[b;rhs]; %#ok<AGROW>
        row=sparse(1,N); row(idx)=-1;
        A=[A;row]; b=[b;-1]; %#ok<AGROW>
    end

    S0=solve_ilp(f,intcon,A,b,Aeq,beq,lb,ub,'max',timeLimit);
    S=S0; if ~isempty(S.x), S.x=S.x(1:n); end
end

% =========================================================================
% OPTIONS / INPUT
% =========================================================================
function opts=normalize_options(opts)
    D=struct('time_limit',500,'max_iterations',10000,'efficiency_tol',1e-8, ...
        'integrality_tol',1e-6,'feasibility_tol',1e-7,'objective_tol',1e-7);
    if isfield(opts,'max_jorge_iterations') && ~isfield(opts,'max_iterations')
        opts.max_iterations=opts.max_jorge_iterations;
    end
    f=fieldnames(D); for k=1:numel(f), if ~isfield(opts,f{k})||isempty(opts.(f{k})), opts.(f{k})=D.(f{k}); end, end
end

function [P,n,p]=validate_problem(P,opts)
    req={'C','lb','ub'}; for k=1:numel(req), if ~isfield(P,req{k}), error('Missing P.%s.',req{k}); end, end
    n=size(P.C,2); p=size(P.C,1); if n<1||p<2, error('P.C must be p-by-n, p>=2.'); end
    if ~isfield(P,'Aeq')||isempty(P.Aeq), P.Aeq=sparse(0,n); P.beq=zeros(0,1); end
    if ~isfield(P,'beq')||isempty(P.beq), P.beq=zeros(size(P.Aeq,1),1); end
    if ~isfield(P,'Aineq')||isempty(P.Aineq), P.Aineq=sparse(0,n); P.bineq=zeros(0,1); end
    if ~isfield(P,'bineq')||isempty(P.bineq), P.bineq=zeros(size(P.Aineq,1),1); end
    if size(P.Aeq,2)~=n||numel(P.beq)~=size(P.Aeq,1)||size(P.Aineq,2)~=n||numel(P.bineq)~=size(P.Aineq,1)
        error('Invalid constraint dimensions.');
    end
    P.Aeq=sparse(P.Aeq); P.beq=double(P.beq(:)); P.Aineq=sparse(P.Aineq); P.bineq=double(P.bineq(:));
    P.C=sparse(P.C); P.lb=double(P.lb(:)); P.ub=double(P.ub(:));
    if numel(P.lb)~=n||numel(P.ub)~=n||any(P.lb<-opts.feasibility_tol)||any(~isfinite(P.lb))||any(~isfinite(P.ub))
        error('Finite nonnegative bounds are required.');
    end
    if max_integer_residual(P.C)>opts.integrality_tol
        error('Integer criterion coefficients are required for exact +1 corner cuts.');
    end
    P.C=sparse(round(P.C));
    if isfield(P,'B')&&~isempty(P.B)&&nnz(P.B)>0, error('Jorge (2009) is linear-only.'); end
    if isfield(P,'d')&&numel(P.d)==n, P.d=double(P.d(:));
    elseif isfield(P,'U')&&numel(P.U)==n, P.d=double(P.U(:)); else, error('Linear utility requires P.d.'); end
    if ~isfield(P,'alpha')||isempty(P.alpha), P.alpha=0; end
end

function r=max_integer_residual(A)
    if isempty(A), r=0; else, v=full(double(A(:))); r=max(abs(v-round(v))); end
end

% =========================================================================
% VALIDATION HELPERS
% =========================================================================
function [x,ok,msg,intres]=validated_integer_point(P,raw,opts,name)
    if isempty(raw), x=[];ok=false;msg=[name ' is empty.'];intres=Inf;return;end
    raw=double(raw(:)); intres=max(abs(raw-round(raw)));
    if intres>opts.integrality_tol, x=[];ok=false;msg=sprintf('%s integrality residual %.3e.',name,intres);return;end
    x=round(raw); fr=feasibility_residual(P,x);
    if fr>opts.feasibility_tol, ok=false;msg=sprintf('%s feasibility residual %.3e.',name,fr);return;end
    ok=true;msg='';
end

function [ok,msg,theta,xhat,intres]=validate_ek_result(P,y,E,opts)
    ok=false;msg='';theta=E.theta;xhat=[];intres=0;
    if ~isfinite(theta)||theta<-opts.objective_tol, msg='EK returned invalid theta.';return;end
    if logical(E.efficient)~=(theta<=opts.efficiency_tol), msg='EK efficient flag inconsistent with theta.';return;end
    if theta<=opts.efficiency_tol, ok=true;return;end
    [xhat,ok0,msg0,intres]=validated_integer_point(P,E.x,opts,'EK dominating point');
    if ~ok0, msg=msg0;return;end
    gain=P.C*(xhat-y);
    if any(gain<-opts.feasibility_tol)||sum(gain)<=opts.efficiency_tol
        msg='EK point does not dominate the candidate.';return;
    end
    if abs(sum(gain)-theta)>opts.objective_tol*(1+abs(theta))
        msg='EK theta inconsistent with criterion gain.';return;
    end
    ok=true;
end

function [ok,msg]=validate_corner_candidate(P,x,Zknown,opts)
    ok=true;msg=''; z=P.C*x;
    for s=1:size(Zknown,1)
        if all(z<=Zknown(s,:).'+opts.feasibility_tol)
            ok=false;msg=sprintf('Corner candidate remains dominated by known outcome %d.',s);return;
        end
    end
end

function r=feasibility_residual(P,x)
    r=max([0;norm(P.Aeq*x-P.beq,Inf);P.Aineq*x-P.bineq;P.lb-x;x-P.ub]);
end
function f=utility_value(P,x), f=double(P.d(:).'*x+P.alpha); end
function X=append_unique_col(X,x), x=round(x(:)); if isempty(X),X=x;elseif ~any(all(X==x,1)),X=[X x];end, end
function Z=append_unique_row(Z,z), z=round(z(:).'); if isempty(Z),Z=z;elseif ~any(all(Z==z,2)),Z=[Z;z];end, end

% =========================================================================
% MISC / RESULT
% =========================================================================
function [rem,expired]=remaining_budget(opts,tStart), rem=opts.time_limit-toc(tStart);expired=rem<=0;rem=max(0.01,rem);end
function s=solver_status(prefix,S), txt=lower(field_text(S,'status','')); if contains(txt,'time'),s='time_limit';elseif contains(txt,'infeasible'),s=[prefix '_infeasible'];elseif isempty(txt),s=[prefix '_failure'];else,s=[prefix '_' regexprep(txt,'[^a-z0-9]+','_')];end,end
function v=field_num(S,f,d), if isstruct(S)&&isfield(S,f)&&~isempty(S.(f))&&(isnumeric(S.(f))||islogical(S.(f))),v=double(S.(f)(1));else,v=d;end,end
function t=field_text(S,f,d), if isstruct(S)&&isfield(S,f)&&~isempty(S.(f)),t=char(string(S.(f)));else,t=d;end,end

function H=empty_hist()
    H=struct('iteration',0,'candidate',[],'candidate_value',NaN,'theta',NaN, ...
        'ek_point',[],'ek_outcome',[],'fiber_point',[],'fiber_outcome',[], ...
        'fiber_value',NaN,'lower',-Inf,'upper',Inf,'next_candidate',[], ...
        'next_value',NaN,'stop_reason','');
end

function R=empty_result()
    R=struct('method','Jorge-2009','status','not_started','utility_type','linear', ...
        'x',[],'fval',NaN,'x_opt',[],'X_opt',[],'f_opt',NaN,'time_sec',NaN,'wall_time',NaN, ...
        'cpu',NaN,'cpu_time',NaN,'solver_time_sec',0,'iterations',0, ...
        'num_LP',0,'num_ILP',0,'num_MIQP',0,'num_subproblems',0,'num_solver_calls',0, ...
        'num_bound_LP',0,'num_initial_ILP',0,'num_efficiency_ILP',0,'num_efficiency_tests',0, ...
        'num_fiber_ILP',0,'num_corner_ILP',0,'num_efficient_visited',0,'visited_points',[], ...
        'candidate_points',[],'criterion_lower',[],'known_outcomes',[],'lower_bound',-Inf, ...
        'upper_bound',Inf,'history',[],'feasibility_residual',NaN,'max_integrality_residual',0, ...
        'optimality_verified',false,'error','','n_lp',0,'n_ilp',0,'n_subproblems',0, ...
        'n_efficiency_tests',0,'n_corner_milp',0,'n_fiber_milp',0,'n_bound_lp',0);
end

function R=finalize(R,tStart)
    R.time_sec=toc(tStart);R.wall_time=R.time_sec;R.cpu=R.time_sec;R.cpu_time=R.time_sec;
    R.num_subproblems=R.num_LP+R.num_ILP+R.num_MIQP;R.num_solver_calls=R.num_subproblems;
    R.x=R.x_opt;R.fval=R.f_opt;R.n_lp=R.num_LP;R.n_ilp=R.num_ILP;R.n_subproblems=R.num_subproblems;
    R.n_efficiency_tests=R.num_efficiency_tests;R.n_corner_milp=R.num_corner_ILP;
    R.n_fiber_milp=R.num_fiber_ILP;R.n_bound_lp=R.num_bound_LP;
end
