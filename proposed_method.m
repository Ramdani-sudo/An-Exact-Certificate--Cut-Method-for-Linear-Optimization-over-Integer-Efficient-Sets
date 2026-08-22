function Result = proposed_method(P,opts)
%PROPOSED_METHOD Exact linear Proposed-GCDS-Wbar using MATLAB INTLINPROG.
%
% Solves
%       max d'*x + alpha
%       s.t. x belongs to the efficient set of VMAX C*x over
%            chi={x in Z_+^n : Aeq*x=beq}.
%
% One iteration consists of exactly:
%   1) one global MILP master over the accumulated signature cuts;
%   2) one minimum-norm witness MILP W_xbar.
%
% No CPLEX, no Python.  The method is LINEAR-UTILITY only in the definitive
% three-method benchmark.  Quadratic data are rejected explicitly.

    if nargin<2 || isempty(opts), opts=struct(); end
    opts=normalize_options(opts);
    tStart=tic;
    Result=empty_result();

    try
        [P,n]=validate_problem(P,opts);
    catch ME
        Result.status='input_error'; Result.error=ME.message;
        Result=finalize(Result,tStart); return;
    end

    R=zeros(0,n); % componentwise-minimal signature antichain
    history=repmat(empty_history(),opts.max_iterations,1);
    hcount=0;

    for k=1:opts.max_iterations
        Result.iterations=k;

        % ==============================================================
        % 1. GLOBAL LINEAR MASTER
        % ==============================================================
        [remaining,expired]=remaining_budget(opts,tStart);
        if expired, Result.status='time_limit'; break; end

        master=solve_master(P,R,remaining);
        Result.n_master=Result.n_master+1;
        Result.num_ILP=Result.num_ILP+1;
        Result.solver_time_sec=Result.solver_time_sec+field_num(master,'time',0);

        if ~master.is_optimal
            Result.status=solver_status('master',master);
            Result.error=field_text(master,'message','');
            break;
        end

        [xbar,okInt,intErr]=integer_vector(master.x,opts.integrality_tol);
        if ~okInt
            Result.status='invalid_master_integrality';
            Result.error=sprintf('Master integrality residual %.3e.',intErr); break;
        end
        [masterOK,res,msg]=validate_master_candidate(P,xbar,R,opts);
        if ~masterOK
            Result.status='invalid_master_solution'; Result.error=msg;
            Result.feasibility_residual=res; break;
        end

        fbar=utility_value(P,xbar);
        if isfinite(master.objective) && ...
                abs(master.objective-fbar)>opts.objective_tol*(1+abs(fbar))
            Result.status='master_objective_mismatch';
            Result.error=sprintf('Solver objective %.15g differs from reconstructed %.15g.', ...
                master.objective,fbar); break;
        end

        % ==============================================================
        % 2. MINIMUM-NORM WITNESS W_xbar
        % ==============================================================
        [remaining,expired]=remaining_budget(opts,tStart);
        if expired, Result.status='time_limit'; break; end

        witness=solve_witness(P,xbar,remaining);
        Result.n_oracle=Result.n_oracle+1;
        Result.num_ILP=Result.num_ILP+1;
        Result.num_witness_ILP=Result.num_witness_ILP+1;
        Result.num_efficiency_tests=Result.num_efficiency_tests+1;
        Result.solver_time_sec=Result.solver_time_sec+field_num(witness,'time',0);

        hcount=hcount+1;
        history(hcount).iteration=k;
        history(hcount).x=xbar;
        history(hcount).f=fbar;
        history(hcount).master_type='ILP';
        history(hcount).master_time=field_num(master,'time',NaN);
        history(hcount).master_nodes=field_num(master,'nodes',NaN);
        history(hcount).witness_time=field_num(witness,'time',NaN);
        history(hcount).witness_status=field_text(witness,'status','');
        history(hcount).witness_objective=field_num(witness,'objective',NaN);

        % W_xbar infeasible iff xbar is efficient.
        if witness.is_infeasible
            Result.status='optimal';
            Result.x=xbar; Result.x_opt=xbar;
            Result.fval=fbar; Result.f_opt=fbar;
            Result.optimality_verified=true;
            Result.num_efficient_examined=1;
            Result.num_efficient_visited=1;
            Result.feasibility_residual=res;
            break;
        end
        if ~witness.is_optimal
            Result.status=solver_status('witness',witness);
            Result.error=field_text(witness,'message',''); break;
        end

        [g,okG,eG]=integer_vector(witness.g,opts.integrality_tol);
        Cg=P.C*g;
        r=max(-g,0);
        z=xbar+g;
        if ~okG
            Result.status='invalid_witness_integrality';
            Result.error=sprintf('Witness g integrality residual %.3e.',eG); break;
        end

        history(hcount).g=g;
        history(hcount).Cg=Cg;
        history(hcount).r=r;
        history(hcount).z=z;

        [wOK,wMsg]=validate_witness(P,xbar,g,Cg,r,z,witness,opts);
        if ~wOK
            Result.status='invalid_witness'; Result.error=wMsg; break;
        end

        % ==============================================================
        % 3. INSERT r=(-g)_+ INTO MINIMAL ANTICHAIN
        % ==============================================================
        [Rnew,inserted]=update_antichain(R,r);
        if ~inserted
            Result.status='duplicate_or_dominated_signature';
            Result.error=['New witness signature is already covered by the current antichain. ' ...
                'This contradicts strict progress and indicates a numerical/model inconsistency.'];
            break;
        end
        R=Rnew;
        Result.num_certificates=Result.num_certificates+1;
    end

    if strcmp(Result.status,'not_started')
        Result.status='iteration_limit';
        Result.error='Maximum Proposed-GCDS iterations reached.';
    end
    Result.signatures=R;
    Result.history=history(1:hcount);
    Result=finalize(Result,tStart);
end

% =========================================================================
% MASTER
% =========================================================================
function S=solve_master(P,R,timeLimit)
    n=numel(P.lb);
    A=P.Aineq; b=P.bineq;
    Aeq=P.Aeq; beq=P.beq;
    lb=P.lb; ub=P.ub;

    % Each signature r imposes OR_{j:r_j>0} x_j <= r_j-1.
    % One binary is introduced for each active component of each signature.
    groups=cell(size(R,1),1);
    nb=0;
    for s=1:size(R,1)
        supp=find(R(s,:)>0);
        groups{s}=supp(:).';
        nb=nb+numel(supp);
    end

    N=n+nb;
    Aaug=[A sparse(size(A,1),nb)];
    AeqAug=[Aeq sparse(size(Aeq,1),nb)];
    bAug=b; beqAug=beq;
    lbAug=[lb;zeros(nb,1)]; ubAug=[ub;ones(nb,1)];
    intcon=1:N;
    f=[P.d(:);zeros(nb,1)];

    q=0;
    for s=1:size(R,1)
        supp=groups{s}; ns=numel(supp);
        if ns==0, error('Stored zero signature is invalid.'); end
        idxB=n+q+(1:ns); q=q+ns;

        rows=sparse(ns,N); rhs=zeros(ns,1);
        for a=1:ns
            j=supp(a); rj=R(s,j);
            % b=1 => x_j <= r_j-1; b=0 => x_j <= ub_j.
            rows(a,j)=1;
            rows(a,idxB(a))=P.ub(j)-rj+1;
            rhs(a)=P.ub(j);
        end
        Aaug=[Aaug;rows]; bAug=[bAug;rhs]; %#ok<AGROW>

        row=sparse(1,N); row(idxB)=-1;
        Aaug=[Aaug;row]; bAug=[bAug;-1]; %#ok<AGROW>
    end

    S=solve_ilp(f,intcon,Aaug,bAug,AeqAug,beqAug,lbAug,ubAug,'max',timeLimit);
    if ~isempty(S.x), S.x=S.x(1:n); end
end

% =========================================================================
% WITNESS W_xbar
% =========================================================================
function S=solve_witness(P,xbar,timeLimit)
    n=numel(xbar); p=size(P.C,1);
    % variables w=[g;t], g integer and t continuous.
    N=2*n;
    f=[P.C.'*ones(p,1);ones(n,1)];
    intcon=1:n;

    % Bounds already impose xbar+g in [0,ub].
    glb=-xbar;
    gub=P.ub-xbar;
    tlb=zeros(n,1);
    tub=max(abs([glb gub]),[],2);
    lb=[glb;tlb]; ub=[gub;tub];

    A=[]; b=[];
    % Cg >= 0
    A=[A; -P.C sparse(p,n)]; b=[b;zeros(p,1)];
    % 1'Cg >= 1
    A=[A; -ones(1,p)*P.C sparse(1,n)]; b=[b;-1];
    % g - t <= 0, -g - t <= 0
    A=[A; speye(n) -speye(n); -speye(n) -speye(n)];
    b=[b;zeros(2*n,1)];

    Aeq=[P.Aeq sparse(size(P.Aeq,1),n)];
    beq=zeros(size(P.Aeq,1),1);

    S0=solve_ilp(f,intcon,A,b,Aeq,beq,lb,ub,'min',timeLimit);
    S=S0;
    if ~isempty(S0.x)
        S.g=S0.x(1:n);
        S.t=S0.x(n+1:end);
    else
        S.g=[]; S.t=[];
    end
end

% =========================================================================
% OPTIONS / INPUT
% =========================================================================
function opts=normalize_options(opts)
    D=struct('time_limit',500,'max_iterations',10000, ...
        'integrality_tol',1e-6,'feasibility_tol',1e-7,'objective_tol',1e-7);
    if isfield(opts,'max_gcds_iterations') && ~isfield(opts,'max_iterations')
        opts.max_iterations=opts.max_gcds_iterations;
    end
    f=fieldnames(D);
    for k=1:numel(f)
        if ~isfield(opts,f{k}) || isempty(opts.(f{k})), opts.(f{k})=D.(f{k}); end
    end
end

function [P,n]=validate_problem(P,opts)
    req={'Aeq','beq','C','lb','ub'};
    for k=1:numel(req), if ~isfield(P,req{k}), error('Missing P.%s.',req{k}); end, end
    n=size(P.Aeq,2);
    if n<1 || size(P.C,2)~=n || size(P.C,1)<2, error('Invalid Aeq/C dimensions.'); end
    if numel(P.beq)~=size(P.Aeq,1) || numel(P.lb)~=n || numel(P.ub)~=n
        error('Inconsistent beq/lb/ub dimensions.');
    end
    if ~isfield(P,'Aineq') || isempty(P.Aineq), P.Aineq=sparse(0,n); P.bineq=zeros(0,1); end
    if ~isfield(P,'bineq') || isempty(P.bineq), P.bineq=zeros(size(P.Aineq,1),1); end
    if size(P.Aineq,2)~=n || numel(P.bineq)~=size(P.Aineq,1), error('Invalid Aineq/bineq dimensions.'); end

    P.Aeq=sparse(P.Aeq); P.beq=double(P.beq(:));
    P.Aineq=sparse(P.Aineq); P.bineq=double(P.bineq(:));
    P.C=sparse(P.C); P.lb=double(P.lb(:)); P.ub=double(P.ub(:));
    if ~isfield(P,'alpha') || isempty(P.alpha), P.alpha=0; end

    if any(abs(P.lb)>opts.feasibility_tol)
        error('Proposed-GCDS certificate model requires P.lb=0.');
    end
    if any(~isfinite(P.ub)) || any(P.ub<0), error('Finite nonnegative P.ub is required.'); end
    if max_integer_residual(P.Aeq)>opts.integrality_tol || ...
       max_integer_residual(P.beq)>opts.integrality_tol || ...
       max_integer_residual(P.C)>opts.integrality_tol
        error('P.Aeq, P.beq and P.C must be integer-valued.');
    end
    P.Aeq=sparse(round(P.Aeq)); P.beq=round(P.beq); P.C=sparse(round(P.C)); P.lb=zeros(n,1);

    if isfield(P,'B') && ~isempty(P.B) && nnz(P.B)>0
        error(['Final three-method campaign is linear. proposed_method with INTLINPROG ' ...
            'does not accept a quadratic upper-level objective.']);
    end
    if isfield(P,'d') && numel(P.d)==n
        P.d=double(P.d(:));
    elseif isfield(P,'U') && numel(P.U)==n
        P.d=double(P.U(:));
    else
        error('Linear utility requires P.d.');
    end
end

function r=max_integer_residual(A)
    if isempty(A), r=0; else, v=full(double(A(:))); r=max(abs(v-round(v))); end
end

% =========================================================================
% VALIDATION
% =========================================================================
function [x,ok,e]=integer_vector(raw,tol)
    if isempty(raw), x=[]; ok=false; e=Inf; return; end
    raw=double(raw(:)); e=max(abs(raw-round(raw))); ok=e<=tol; x=round(raw);
end

function [ok,res,msg]=validate_master_candidate(P,x,R,opts)
    vals=[norm(P.Aeq*x-P.beq,Inf); max([0;P.Aineq*x-P.bineq]); ...
        max([0;P.lb-x]); max([0;x-P.ub])];
    res=max(vals); ok=res<=opts.feasibility_tol; msg='';
    if ~ok, msg=sprintf('Master feasibility residual %.3e.',res); return; end
    for s=1:size(R,1)
        r=R(s,:).'; supp=find(r>0);
        if isempty(supp) || ~any(x(supp)<=r(supp)-1+opts.feasibility_tol)
            ok=false; msg=sprintf('Master candidate violates signature cut %d.',s); return;
        end
    end
end

function [ok,msg]=validate_witness(P,xbar,g,Cg,r,z,S,opts)
    tol=opts.feasibility_tol; ok=false; msg='';
    if norm(P.Aeq*g,Inf)>tol, msg='Witness violates Aeq*g=0.'; return; end
    if norm(z-(xbar+g),Inf)>tol || norm(P.Aeq*z-P.beq,Inf)>tol
        msg='Witness point z=xbar+g is inconsistent or infeasible.'; return;
    end
    if any(z<P.lb-tol) || any(z>P.ub+tol), msg='Witness z violates coordinate bounds.'; return; end
    if norm(P.C*g-Cg,Inf)>tol || any(Cg<-tol) || sum(Cg)<1-tol
        msg='Witness violates Cg>=0 and 1''*Cg>=1.'; return;
    end
    if norm(max(-g,0)-r,Inf)>tol || all(r==0) || any(r>xbar+tol)
        msg='Invalid activation signature r=(-g)_+.'; return;
    end
    exactObj=sum(abs(g))+sum(Cg);
    if isfinite(S.objective) && abs(S.objective-exactObj)>opts.objective_tol*(1+abs(exactObj))
        msg=sprintf('Witness objective mismatch: %.15g vs %.15g.',S.objective,exactObj); return;
    end
    ok=true;
end

function [Rnew,inserted]=update_antichain(R,rnew)
    rnew=reshape(round(rnew),1,[]);
    if all(rnew==0), error('Zero signature is invalid.'); end
    if isempty(R), Rnew=rnew; inserted=true; return; end
    if any(all(R<=rnew,2)), Rnew=R; inserted=false; return; end
    keep=~all(R>=rnew,2); Rnew=[R(keep,:);rnew]; inserted=true;
end

% =========================================================================
% MISC
% =========================================================================
function f=utility_value(P,x), f=double(P.d(:).'*x+P.alpha); end

function [rem,expired]=remaining_budget(opts,tStart)
    rem=opts.time_limit-toc(tStart); expired=rem<=0; rem=max(0.01,rem);
end

function s=solver_status(prefix,S)
    txt=lower(field_text(S,'status',''));
    if contains(txt,'time'), s='time_limit';
    elseif contains(txt,'infeasible'), s=[prefix '_infeasible'];
    elseif isempty(txt), s=[prefix '_failure'];
    else, s=[prefix '_' regexprep(txt,'[^a-z0-9]+','_')]; end
end

function v=field_num(S,f,d)
    if isstruct(S)&&isfield(S,f)&&~isempty(S.(f))&&(isnumeric(S.(f))||islogical(S.(f)))
        v=double(S.(f)(1)); else, v=d; end
end
function t=field_text(S,f,d)
    if isstruct(S)&&isfield(S,f)&&~isempty(S.(f)), t=char(string(S.(f))); else, t=d; end
end

function H=empty_history()
    H=struct('iteration',0,'x',[],'f',NaN,'master_type','', ...
        'master_time',NaN,'master_nodes',NaN,'witness_time',NaN, ...
        'witness_status','','g',[],'Cg',[],'r',[],'z',[],'witness_objective',NaN);
end

function R=empty_result()
    R=struct('method','Proposed-GCDS-Wbar','status','not_started','utility_type','linear', ...
        'x',[],'fval',NaN,'x_opt',[],'f_opt',NaN,'time_sec',NaN,'wall_time',NaN, ...
        'cpu',NaN,'cpu_time',NaN,'solver_time_sec',0,'iterations',0, ...
        'n_master',0,'n_oracle',0,'num_LP',0,'num_ILP',0,'num_MIQP',0, ...
        'num_subproblems',0,'n_subproblems',0,'num_witness_ILP',0, ...
        'num_efficiency_tests',0,'num_efficient_examined',0,'num_efficient_visited',0, ...
        'num_certificates',0,'num_solver_calls',0,'signatures',[],'history',[], ...
        'feasibility_residual',NaN,'optimality_verified',false,'error','');
end

function R=finalize(R,tStart)
    R.time_sec=toc(tStart); R.wall_time=R.time_sec; R.cpu=R.time_sec; R.cpu_time=R.time_sec;
    R.num_subproblems=R.num_LP+R.num_ILP+R.num_MIQP;
    R.n_subproblems=R.num_subproblems; R.num_solver_calls=R.num_subproblems;
end
