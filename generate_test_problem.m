function [P,Info] = generate_test_problem(mode,n,m,p,seed,opts)
%GENERATE_TEST_PROBLEM Reproducible standard-form benchmark generator.
%
%   [P,Info] = generate_test_problem(mode,n,m,p,seed)
%   [P,Info] = generate_test_problem(mode,n,m,p,seed,opts)
%
% mode : 'linear' or 'quadratic'
% n    : number of STRUCTURAL decision variables y
% m    : number of resource constraints
% p    : number of maximized MOILP criteria
% seed : MATLAB RNG seed
%
% The generator follows the parameter ranges retained in the experimental
% programs developed for this project:
%   density(G)       = 0.75
%   nonzero G_ij     in [1,30]
%   b_i              in [50,100]
%   C_ij             in [-10,10] with controlled conflicts
%   linear d_j       in [-10,10]
%   quadratic B_ij   in [-100,100], symmetric and indefinite
%   quadratic U_j    in [-100,100]
%   density(B)       = 0.35 on the upper triangle
%
% The structural model
%
%       G*y <= b,  y >= 0 integer
%
% is converted EXACTLY to equality standard form by integer slacks s:
%
%       G*y + s = b,  x=(y,s) >= 0 integer.
%
% Criteria and the scalar utility have zero slack coefficients. Therefore
% this conversion does not alter Pareto dominance or the scalar objective.
%
% No exhaustive enumeration of feasible or efficient solutions is performed.

    if nargin<6 || isempty(opts), opts=struct(); end
    opts=normalize_options(opts);

    mode=lower(char(string(mode)));
    if ~ismember(mode,{'linear','quadratic'})
        error('mode must be ''linear'' or ''quadratic''.');
    end
    validateattributes(n,{'numeric'},{'scalar','integer','>=',2},mfilename,'n');
    validateattributes(m,{'numeric'},{'scalar','integer','>=',1},mfilename,'m');
    validateattributes(p,{'numeric'},{'scalar','integer','>=',2},mfilename,'p');
    validateattributes(seed,{'numeric'},{'scalar','integer','>=',0},mfilename,'seed');

    rng(seed,'twister');

    % ------------------------------------------------------------------
    % 1. Jorge-inspired positive resource system G*y <= b.
    % ------------------------------------------------------------------
    mask=rand(m,n)<opts.density;
    for j=1:n
        if ~any(mask(:,j)), mask(randi(m),j)=true; end
    end
    for i=1:m
        desired=min(2,n);
        if nnz(mask(i,:))<desired
            idx=randperm(n,desired);
            mask(i,idx)=true;
        end
    end

    G=zeros(m,n);
    G(mask)=randi(opts.Amax,nnz(mask),1); % 1,...,30
    b=randi([opts.bmin,opts.bmax],m,1);
    G=sparse(G);

    % Every structural variable has a finite bound implied by G*y <= b.
    ubY=zeros(n,1);
    for j=1:n
        rows=find(G(:,j)>0);
        ubY(j)=min(floor(full(b(rows))./full(G(rows,j))));
    end

    % ------------------------------------------------------------------
    % 2. Mixed-sign controlled-conflict Pareto criteria.
    % ------------------------------------------------------------------
    [Cy,ObjStats]=generate_objective_matrix(p,n,opts);

    % ------------------------------------------------------------------
    % 3. Exact equality standard form x=(y,s).
    % ------------------------------------------------------------------
    nt=n+m;
    Aeq=[G speye(m)];
    C=sparse([Cy zeros(p,m)]);

    P=struct();
    P.name=sprintf('%s_n%d_m%d_p%d_seed%d',upper(mode(1)),n,m,p,seed);
    P.utility_type=mode;
    P.Aeq=sparse(Aeq);
    P.beq=double(b(:));
    P.Aineq=sparse(0,nt);
    P.bineq=zeros(0,1);
    P.C=C;
    P.lb=zeros(nt,1);
    P.ub=double([ubY;b]);
    P.alpha=0;

    % Structural representation retained only for display/reproducibility.
    P.G=G;
    P.original_b=double(b(:));
    P.C_struct=double(Cy);
    P.structural_n=n;
    P.num_slacks=m;
    P.seed=seed;
    P.objective_generation_stats=ObjStats;

    % y=0, s=b is always a guaranteed integer feasible point.
    P.feasible_seed_point=[zeros(n,1);double(b(:))];

    if strcmp(mode,'linear')
        dY=random_nonzero_vector(n,-opts.dmax,opts.dmax);
        P.d=[dY;zeros(m,1)];
        P.B=sparse(nt,nt);
        P.U=P.d; % compatibility field; explicit utility_type remains linear
    else
        [By,UY,QStats]=generate_indefinite_quadratic(n,opts);
        B=sparse(nt,nt);
        B(1:n,1:n)=sparse(By);
        P.B=B;
        P.U=[UY;zeros(m,1)];
        P.d=zeros(nt,1); % harmless compatibility field
        P.quadratic_generation_stats=QStats;
    end

    % ------------------------------------------------------------------
    % 4. Mathematical admissibility checks.
    % ------------------------------------------------------------------
    x0=P.feasible_seed_point;
    feasResidual=norm(P.Aeq*x0-P.beq,Inf);
    if feasResidual>1e-12 || any(x0<P.lb) || any(x0>P.ub)
        error('Internal generator error: guaranteed feasible point is invalid.');
    end
    if max_integer_residual(P.Aeq)>0 || max_integer_residual(P.beq)>0 || ...
            max_integer_residual(P.C)>0
        error('Internal generator error: Aeq, beq and C must be integer-valued.');
    end
    if any(~isfinite(P.ub)) || any(P.ub<0)
        error('Internal generator error: finite nonnegative bounds are required.');
    end

    % ------------------------------------------------------------------
    % 5. Lightweight metadata only -- NO exhaustive enumeration.
    % ------------------------------------------------------------------
    Info=struct();
    Info.valid=true;
    Info.mode=mode;
    Info.seed=seed;
    Info.n_structural=n;
    Info.m=m;
    Info.p=p;
    Info.n_total=nt;
    Info.G_density=nnz(G)/(m*n);
    Info.known_feasible_x=x0;
    Info.known_feasible_residual=feasResidual;
    Info.ub_structural=ubY;
    Info.objective_generation_stats=ObjStats;
    if strcmp(mode,'quadratic')
        Info.quadratic_generation_stats=P.quadratic_generation_stats;
    end
end

% =========================================================================
% FIXED GENERATION PARAMETERS
% =========================================================================
function opts=normalize_options(opts)
    D=struct();
    D.density=0.75;
    D.Amax=30;
    D.bmin=50;
    D.bmax=100;
    D.Cmin=-10;
    D.Cmax=10;
    D.conflict_strength=0.80;
    D.min_tradeoff_variable_fraction=0.70;
    D.max_objective_cosine=0.45;
    D.dmax=10;
    D.qdensity=0.35;
    D.Bmax=100;
    D.Umax=100;
    D.min_abs_quadratic_eigenvalue=1e-7;

    fn=fieldnames(D);
    for k=1:numel(fn)
        if ~isfield(opts,fn{k}) || isempty(opts.(fn{k})), opts.(fn{k})=D.(fn{k}); end
    end
end

% =========================================================================
% CONTROLLED-CONFLICT OBJECTIVES
% =========================================================================
function [C,S]=generate_objective_matrix(p,n,opts)
    maxNeg=abs(opts.Cmin);
    maxPos=opts.Cmax;
    bestC=[]; bestScore=-Inf; bestS=struct();

    for tries=1:500
        C=zeros(p,n);
        pref=repmat(1:p,1,ceil(n/p));
        pref=pref(1:n);
        pref=pref(randperm(n));

        for j=1:n
            q=pref(j);
            for i=1:p
                if i==q
                    C(i,j)=randi(maxPos);
                else
                    mag=randi(maxNeg);
                    if rand<opts.conflict_strength
                        C(i,j)=-mag;
                    else
                        if rand<0.5, C(i,j)=-mag; else, C(i,j)=randi(maxPos); end
                    end
                end
            end
        end

        perturb=randi(3,p,n)-2; % {-1,0,1}
        C=max(opts.Cmin,min(opts.Cmax,C+perturb));

        good=true;
        for i=1:p
            good=good && any(C(i,:)>0) && any(C(i,:)<0);
        end
        if ~good, continue; end

        Sc=objective_matrix_stats(C);
        score=2*Sc.tradeoff_variable_fraction-max(0,Sc.max_pairwise_cosine);
        if score>bestScore, bestScore=score; bestC=C; bestS=Sc; end
        if Sc.tradeoff_variable_fraction>=opts.min_tradeoff_variable_fraction && ...
                Sc.max_pairwise_cosine<=opts.max_objective_cosine
            S=Sc; S.strict_conflict_target_met=true; return;
        end
    end

    if isempty(bestC)
        C=zeros(p,n);
        for i=1:p
            C(i,:)=random_nonzero_vector(n,opts.Cmin,opts.Cmax).';
        end
        S=objective_matrix_stats(C);
    else
        C=bestC; S=bestS;
    end
    S.strict_conflict_target_met=false;
end

function S=objective_matrix_stats(C)
    p=size(C,1);
    trade=(max(C,[],1)>0) & (min(C,[],1)<0);
    S=struct();
    S.tradeoff_variable_fraction=mean(trade);
    N=sqrt(sum(C.^2,2));
    Cos=(C*C.')./max(N*N.',eps);
    if p<=1
        S.max_pairwise_cosine=NaN;
        S.min_pairwise_cosine=NaN;
    else
        vals=Cos(~eye(p));
        S.max_pairwise_cosine=max(vals);
        S.min_pairwise_cosine=min(vals);
    end
end

% =========================================================================
% QUADRATIC UTILITY
% =========================================================================
function [B,U,S]=generate_indefinite_quadratic(n,opts)
    bestB=[]; bestScore=-Inf; bestEig=[];
    for tries=1:500
        B=zeros(n,n);
        for i=1:n
            for j=i:n
                if rand<=opts.qdensity
                    v=randi(2*opts.Bmax+1)-opts.Bmax-1;
                    while v==0, v=randi(2*opts.Bmax+1)-opts.Bmax-1; end
                    B(i,j)=v; B(j,i)=v;
                end
            end
        end

        for j=1:n
            if all(B(:,j)==0)
                i=randi(n);
                v=randi(2*opts.Bmax+1)-opts.Bmax-1;
                while v==0, v=randi(2*opts.Bmax+1)-opts.Bmax-1; end
                B(i,j)=v; B(j,i)=v;
            end
        end

        ev=eig((B+B')/2);
        score=min(max(ev),-min(ev));
        if score>bestScore, bestScore=score; bestB=B; bestEig=ev; end
        if min(ev)<-opts.min_abs_quadratic_eigenvalue && ...
                max(ev)>opts.min_abs_quadratic_eigenvalue
            bestB=B; bestEig=ev; break;
        end
    end

    B=round(bestB);
    U=random_nonzero_vector(n,-opts.Umax,opts.Umax);
    S=struct();
    S.type='indefinite';
    S.requested_density=opts.qdensity;
    S.realized_density=nnz(B)/numel(B);
    S.min_eigenvalue=min(bestEig);
    S.max_eigenvalue=max(bestEig);
    S.is_indefinite=S.min_eigenvalue<-opts.min_abs_quadratic_eigenvalue && ...
        S.max_eigenvalue>opts.min_abs_quadratic_eigenvalue;
    if ~S.is_indefinite, error('Failed to generate an indefinite quadratic matrix B.'); end
end

function v=random_nonzero_vector(n,lo,hi)
    if lo>hi, error('Invalid coefficient range.'); end
    width=hi-lo+1;
    v=randi(width,n,1)+lo-1;
    if all(v==0), v(randi(n))=max(1,hi); end
end

function r=max_integer_residual(A)
    if isempty(A), r=0; return; end
    v=full(double(A(:))); r=max(abs(v-round(v)));
end
