function Result = boland_method(P,opts)
%BOLAND_METHOD Boland--Charkhgard--Savelsbergh (2017), Algorithm 3.
%
% Definitive MATLAB-only implementation for the linear MAX/MAX benchmark.
% The paper is MIN/MIN; internally we use
%       z(x)=-C*x,   f(x)=-(d'*x+alpha).
%
% Continuous preprocessing LPs -> LINPROG.
% Find-LB-Obj, Find-NDP and Find-Best -> INTLINPROG.
% epsilon=1 is exact because all criterion values are integer.

    if nargin<2 || isempty(opts), opts=struct(); end
    opts=normalize_options(opts);
    tStart=tic;
    Result=empty_result();

    try
        [P,n,p]=validate_problem(P,opts);
    catch ME
        Result.status='input_error'; Result.error=ME.message;
        Result=finalize(Result,P,[],NaN,tStart,NaN,[]); return;
    end

    Z=-full(double(P.C));
    fcoeff=-double(P.d(:));

    % ================================================================
    % PREPROCESSING: M_j=max_{X_LP} z_j(x).
    % ================================================================
    M=zeros(p,1);
    for j=1:p
        [remaining,expired]=remaining_budget(opts,tStart);
        if expired
            Result.status='time_limit';Result.error='Time limit during Boland preprocessing.';
            Result=finalize(Result,P,[],NaN,tStart,NaN,[]);return;
        end
        s=solve_lp(Z(j,:).',P.Aineq,P.bineq,P.Aeq,P.beq,P.lb,P.ub,'max',remaining);
        Result.num_LP=Result.num_LP+1;Result.num_preprocess_LP=Result.num_preprocess_LP+1;
        Result=accumulate(Result,s,'preprocess');
        if ~s.is_optimal
            Result.status=solver_status('criterion_bound_lp',s);Result.error=field_text(s,'message','');
            Result=finalize(Result,P,[],NaN,tStart,NaN,[]);return;
        end
        M(j)=s.objective;
    end
    Result.criterion_upper=M;

    % Published initial global upper bound f^u=max_{X_LP} f(x).
    [remaining,expired]=remaining_budget(opts,tStart);
    if expired
        Result.status='time_limit';Result=finalize(Result,P,[],NaN,tStart,NaN,[]);return;
    end
    sup=solve_lp(fcoeff,P.Aineq,P.bineq,P.Aeq,P.beq,P.lb,P.ub,'max',remaining);
    Result.num_LP=Result.num_LP+1;Result.num_preprocess_LP=Result.num_preprocess_LP+1;
    Result=accumulate(Result,sup,'preprocess');
    if ~sup.is_optimal
        Result.status=solver_status('f_upper_lp',sup);Result.error=field_text(sup,'message','');
        Result=finalize(Result,P,[],NaN,tStart,NaN,[]);return;
    end
    fu=f_value(P,sup.x);
    Result.initial_paper_upper_bound=fu;

    % ================================================================
    % INITIAL OBJECT: Find-LB-Obj(empty,null,null).
    % ================================================================
    rootObj=empty_object(p);rootObj.id=1;
    [slo,expired]=solve_object_bound(P,Z,fcoeff,M,rootObj,opts,tStart);
    if expired
        Result.status='time_limit';Result.error='Time limit before initial Find-LB-Obj.';
        Result=finalize(Result,P,[],fu,tStart,NaN,[]);return;
    end
    Result=register_object_bound(Result,slo);
    if slo.is_infeasible
        Result.status='infeasible';Result.error='Initial Find-LB-Obj is infeasible.';
        Result=finalize(Result,P,[],fu,tStart,NaN,[]);return;
    end
    if ~slo.is_optimal
        Result.status=solver_status('find_lb_obj',slo);Result.error=field_text(slo,'message','');
        Result=finalize(Result,P,[],fu,tStart,NaN,[]);return;
    end
    [xlo,ok,msg]=validated_integer_point(P,slo.x,opts,'initial Find-LB-Obj point');
    if ~ok
        Result.status='invalid_object_bound';Result.error=msg;
        Result=finalize(Result,P,[],fu,tStart,NaN,[]);return;
    end
    rootObj.xlb=xlo;rootObj.fl=f_value(P,xlo);

    queue=rootObj;
    Result.num_objects_created=1;
    upperImprovers=zeros(n,0);
    allNDP=zeros(n,0);
    allEff=zeros(n,0);
    xu=[];nextId=2;
    history=struct('iteration',{},'object_id',{},'lower_bound',{},'upper_bound',{}, ...
        'object_bound_point',{},'nondominated_point',{},'efficient_point',{}, ...
        'efficient_value',{},'reused_efficient',{},'children_generated',{},'stop_reason',{});
    lastGlobalLower=rootObj.fl;

    % ================================================================
    % ALGORITHM 3
    % ================================================================
    for it=1:opts.max_iterations
        if isempty(queue),break;end
        [queue,obj]=pop_min_bound(queue);
        Result.iterations=Result.iterations+1;
        Result.num_objects_explored=Result.num_objects_explored+1;
        Result.num_candidates=Result.num_candidates+1;
        fl=obj.fl;lastGlobalLower=fl;

        rec=empty_iteration_record();
        rec.iteration=Result.iterations;rec.object_id=obj.id;
        rec.lower_bound=fl;rec.upper_bound=fu;rec.object_bound_point=obj.xlb;

        if ~isempty(xu)&&fl>=fu-opts.objective_tol
            Result.status='optimal';Result.optimality_verified=true;
            rec.stop_reason='bound_closed';history(end+1)=rec; %#ok<AGROW>
            break;
        end

        xlo=obj.xlb;zlo=Z*xlo;

        % Reuse an incumbent-improving efficient point when admissible.
        reuseIdx=[];
        if ~isempty(upperImprovers)
            Zi=Z*upperImprovers;
            reuseIdx=find(all(Zi<=zlo+opts.feasibility_tol,1),1,'first');
        end

        if ~isempty(reuseIdx)
            xn=upperImprovers(:,reuseIdx);xf=xn;
            Result.num_reused_efficient_points=Result.num_reused_efficient_points+1;
            rec.reused_efficient=true;
        else
            % --------------------------------------------------------
            % Find-NDP(z(xlo)): min sum_j z_j(x), z(x)<=z(xlo).
            % --------------------------------------------------------
            [remaining,expired]=remaining_budget(opts,tStart);
            if expired
                Result.status='time_limit';Result.error='Time limit before Find-NDP.';
                rec.stop_reason='time_limit';history(end+1)=rec;break; %#ok<AGROW>
            end
            ndp=solve_x_milp(P,sum(Z,1).','min',Z,zlo,remaining);
            Result.num_ILP=Result.num_ILP+1;Result.num_find_ndp_ILP=Result.num_find_ndp_ILP+1;
            Result=accumulate(Result,ndp,'find_ndp');
            if ~ndp.is_optimal
                Result.status=solver_status('find_ndp',ndp);Result.error=field_text(ndp,'message','');
                rec.stop_reason=Result.status;history(end+1)=rec;break; %#ok<AGROW>
            end
            [xn,ok,msg]=validated_integer_point(P,ndp.x,opts,'Find-NDP point');
            if ~ok||any(Z*xn>zlo+opts.feasibility_tol)
                Result.status='invalid_find_ndp';if ok,Result.error='Find-NDP violates z(x)<=z(xlo).';else,Result.error=msg;end
                rec.stop_reason=Result.status;history(end+1)=rec;break; %#ok<AGROW>
            end
            allNDP=append_unique_col(allNDP,xn);

            if norm(Z*xn-zlo,Inf)<=opts.feasibility_tol
                xf=xlo;
            else
                % Find-Best(xn): min f(x), z(x)<=z(xn).
                [remaining,expired]=remaining_budget(opts,tStart);
                if expired
                    Result.status='time_limit';Result.error='Time limit before Find-Best.';
                    rec.stop_reason='time_limit';history(end+1)=rec;break; %#ok<AGROW>
                end
                bst=solve_x_milp(P,fcoeff,'min',Z,Z*xn,remaining);
                Result.num_ILP=Result.num_ILP+1;Result.num_find_best_ILP=Result.num_find_best_ILP+1;
                Result=accumulate(Result,bst,'find_best');
                if ~bst.is_optimal
                    Result.status=solver_status('find_best',bst);Result.error=field_text(bst,'message','');
                    rec.stop_reason=Result.status;history(end+1)=rec;break; %#ok<AGROW>
                end
                [xf,ok,msg]=validated_integer_point(P,bst.x,opts,'Find-Best point');
                if ~ok||any(Z*xf>Z*xn+opts.feasibility_tol)
                    Result.status='invalid_find_best';if ok,Result.error='Find-Best violates z(x)<=z(xn).';else,Result.error=msg;end
                    rec.stop_reason=Result.status;history(end+1)=rec;break; %#ok<AGROW>
                end
            end
        end

        allEff=append_unique_col(allEff,xf);
        fxf=f_value(P,xf);
        rec.nondominated_point=xn;rec.efficient_point=xf;
        rec.efficient_value=utility_value(P,xf);
        if isempty(xu)||fxf<fu-opts.objective_tol
            fu=fxf;xu=xf;
            upperImprovers=append_unique_col(upperImprovers,xf);
            Result.num_incumbent_improvements=Result.num_incumbent_improvements+1;
        end
        rec.upper_bound=fu;

        if fl>=fu-opts.objective_tol
            Result.status='optimal';Result.optimality_verified=true;
            rec.stop_reason='lower_ge_upper';history(end+1)=rec; %#ok<AGROW>
            break;
        end

        % ------------------------------------------------------------
        % Criterion-space decomposition.
        % ------------------------------------------------------------
        [children,nextId]=decompose_object(obj,Z*xn,M,nextId);
        rec.children_generated=numel(children);

        for cc=1:numel(children)
            child=children(cc);
            [sChild,expired]=solve_object_bound(P,Z,fcoeff,M,child,opts,tStart);
            if expired
                Result.status='time_limit';Result.error='Time limit before child Find-LB-Obj.';
                rec.stop_reason='time_limit';break;
            end
            Result=register_object_bound(Result,sChild);
            if sChild.is_infeasible
                Result.num_objects_pruned_infeasible=Result.num_objects_pruned_infeasible+1;
                continue;
            end
            if ~sChild.is_optimal
                Result.status=solver_status('find_lb_obj',sChild);Result.error=field_text(sChild,'message','');
                rec.stop_reason=Result.status;break;
            end
            [xb,ok,msg]=validated_integer_point(P,sChild.x,opts,'Find-LB-Obj point');
            if ~ok
                Result.status='invalid_object_bound';Result.error=msg;rec.stop_reason=Result.status;break;
            end
            child.xlb=xb;child.fl=f_value(P,xb);
            if isempty(xu)||child.fl<fu-opts.objective_tol
                queue(end+1)=child; %#ok<AGROW>
                Result.num_objects_created=Result.num_objects_created+1;
            else
                Result.num_objects_pruned_by_bound=Result.num_objects_pruned_by_bound+1;
            end
        end
        history(end+1)=rec; %#ok<AGROW>
        if ~strcmp(Result.status,'not_started'),break;end
    end

    if strcmp(Result.status,'not_started')
        if isempty(queue)&&~isempty(xu)
            Result.status='optimal';Result.optimality_verified=true;
        elseif Result.iterations>=opts.max_iterations
            Result.status='iteration_limit';Result.error='Maximum Boland iterations reached.';
        else
            Result.status='unknown_stop';
        end
    end

    Result.history=history;Result.visited_points=allEff;
    Result.num_efficient_visited=size(allEff,2);
    Result.num_nondominated_points_generated=size(allNDP,2);
    Result=finalize(Result,P,xu,fu,tStart,lastGlobalLower,queue);
end

% =========================================================================
% X-ONLY MILP WITH OPTIONAL Z*x <= zbar
% =========================================================================
function S=solve_x_milp(P,c,sense,Z,zbar,timeLimit)
    A=P.Aineq;b=P.bineq;
    if ~isempty(Z),A=[A;sparse(Z)];b=[b;double(zbar(:))];end
    S=solve_ilp(c,1:numel(P.lb),A,b,P.Aeq,P.beq,P.lb,P.ub,sense,timeLimit);
end

% =========================================================================
% FIND-LB-OBJ OBJECT MILP
% =========================================================================
function [S,expired]=solve_object_bound(P,Z,fcoeff,M,obj,opts,tStart)
    [remaining,expired]=remaining_budget(opts,tStart);
    if expired,S=struct();return;end
    n=numel(P.lb);p=numel(M);

    % Collect every disjunction: rows of Ytilde plus the optional guide.
    groups={};
    for i=1:size(obj.Ytilde,1)
        y=obj.Ytilde(i,:).';
        if any(isfinite(y)),groups{end+1}=y;end %#ok<AGROW>
    end
    if ~isempty(obj.guide)&&any(isfinite(obj.guide))
        groups{end+1}=obj.guide(:); %#ok<AGROW>
    end

    nb=0;
    for g=1:numel(groups),nb=nb+nnz(isfinite(groups{g}));end
    N=n+nb;
    A=[P.Aineq sparse(size(P.Aineq,1),nb)];b=P.bineq;
    Aeq=[P.Aeq sparse(size(P.Aeq,1),nb)];beq=P.beq;
    lb=[P.lb;zeros(nb,1)];ub=[P.ub;ones(nb,1)];
    intcon=1:N;f=[fcoeff;zeros(nb,1)];

    % z(x)>=yL for every finite lower-bound component.
    for j=1:p
        if isfinite(obj.yL(j))
            row=sparse(1,N);row(1:n)=-Z(j,:);
            A=[A;row];b=[b;-obj.yL(j)]; %#ok<AGROW>
        end
    end

    next=n;
    for g=1:numel(groups)
        yg=groups{g};J=find(isfinite(yg));idx=zeros(1,numel(J));
        rows=sparse(numel(J),N);rhs=zeros(numel(J),1);
        for a=1:numel(J)
            j=J(a);next=next+1;idx(a)=next;
            % z_j <= M_j + (yg_j-1-M_j)*b_j.
            rows(a,1:n)=Z(j,:);
            rows(a,next)=-(yg(j)-1-M(j));
            rhs(a)=M(j);
        end
        A=[A;rows];b=[b;rhs]; %#ok<AGROW>
        % Exactly one disjunct is selected, as in the paper formulation.
        erow=sparse(1,N);erow(idx)=1;
        Aeq=[Aeq;erow];beq=[beq;1]; %#ok<AGROW>
    end

    S0=solve_ilp(f,intcon,A,b,Aeq,beq,lb,ub,'min',remaining);
    S=S0;S.num_disjunction_binaries=nb;S.num_disjunction_groups=numel(groups);
    if ~isempty(S.x),S.x=S.x(1:n);end
end

% =========================================================================
% BOLAND OBJECT DECOMPOSITION (same mathematical scheme)
% =========================================================================
function [children,nextId]=decompose_object(obj,zxn,M,nextId)
    p=numel(M);yL=obj.yL;
    if isempty(obj.guide)
        y=object_upper_corner(obj,M);guideIsNull=true;
    else
        y=obj.guide;guideIsNull=false;
    end
    yhatL=max(yL,min(y,zxn));
    children=repmat(empty_object(p),0,1);

    if ~guideIsNull
        yp=-inf(p,1);ypp=-inf(p,1);
        for j=1:p
            if zxn(j)>y(j)&&zxn(j)>yhatL(j),yp(j)=zxn(j);end
            if zxn(j)<y(j)&&y(j)>yhatL(j),ypp(j)=y(j);end
        end
        if any(isfinite(yp))&&any(isfinite(ypp))
            c=empty_object(p);c.id=nextId;nextId=nextId+1;c.yL=yhatL;c.guide=[];
            Y=prune_envelope_for_pair(obj.Ytilde,yp,ypp);c.Ytilde=[Y;yp.';ypp.'];
            children(end+1)=c; %#ok<AGROW>
        end
    end

    yh=-inf(p,1);
    for j=1:p,if yhatL(j)>yL(j),yh(j)=yhatL(j);end,end
    if any(isfinite(yh))
        c=empty_object(p);c.id=nextId;nextId=nextId+1;c.yL=yL;c.guide=yh;
        c.Ytilde=prune_envelope_for_guide(obj.Ytilde,yh);children(end+1)=c; %#ok<AGROW>
    end
end

function bu=object_upper_corner(obj,M)
    p=numel(M);R=[];
    for i=1:size(obj.Ytilde,1)
        yi=obj.Ytilde(i,:).';theta=find(isfinite(yi));ri=M;
        if numel(theta)==1,ri(theta)=yi(theta);end
        R(:,end+1)=ri; %#ok<AGROW>
    end
    rg=M;
    if ~isempty(obj.guide)
        yg=obj.guide(:);theta=find(isfinite(yg));if numel(theta)==1,rg(theta)=yg(theta);end
    end
    R(:,end+1)=rg;bu=min(R,[],2);
end

function Y=prune_envelope_for_pair(Y,yp,ypp)
    if isempty(Y),return;end
    keep=true(size(Y,1),1);
    for i=1:size(Y,1),yi=Y(i,:).';if leq_inf(yp,yi)||leq_inf(ypp,yi),keep(i)=false;end,end
    Y=Y(keep,:);
end
function Y=prune_envelope_for_guide(Y,yh)
    if isempty(Y),return;end
    keep=true(size(Y,1),1);for i=1:size(Y,1),if leq_inf(yh,Y(i,:).'),keep(i)=false;end,end
    Y=Y(keep,:);
end
function tf=leq_inf(a,b),I=isfinite(a);tf=all(~I|(a<=b));end
function [Q,obj]=pop_min_bound(Q),vals=[Q.fl];ids=[Q.id];[~,ord]=sortrows([vals(:),ids(:)],[1 2]);idx=ord(1);obj=Q(idx);Q(idx)=[];end
function o=empty_object(p),o=struct('id',0,'Ytilde',zeros(0,p),'guide',[],'yL',-inf(p,1),'xlb',[],'fl',Inf);end

% =========================================================================
% OPTIONS / VALIDATION
% =========================================================================
function opts=normalize_options(opts)
    D=struct('time_limit',500,'max_iterations',100000,'integrality_tol',1e-6, ...
        'feasibility_tol',1e-7,'objective_tol',1e-7);
    f=fieldnames(D);for k=1:numel(f),if ~isfield(opts,f{k})||isempty(opts.(f{k})),opts.(f{k})=D.(f{k});end,end
end

function [P,n,p]=validate_problem(P,opts)
    req={'C','lb','ub','Aeq','beq'};for k=1:numel(req),if ~isfield(P,req{k}),error('Missing P.%s.',req{k});end,end
    n=size(P.C,2);p=size(P.C,1);if p<2,error('Boland requires p>=2.');end
    if ~isfield(P,'Aineq')||isempty(P.Aineq),P.Aineq=sparse(0,n);P.bineq=zeros(0,1);end
    if ~isfield(P,'bineq')||isempty(P.bineq),P.bineq=zeros(size(P.Aineq,1),1);end
    P.Aeq=sparse(P.Aeq);P.beq=double(P.beq(:));P.Aineq=sparse(P.Aineq);P.bineq=double(P.bineq(:));
    P.C=sparse(P.C);P.lb=double(P.lb(:));P.ub=double(P.ub(:));
    if size(P.Aeq,2)~=n||numel(P.beq)~=size(P.Aeq,1)||size(P.Aineq,2)~=n||numel(P.bineq)~=size(P.Aineq,1)
        error('Constraint dimension mismatch.');end
    if any(P.lb<-opts.feasibility_tol)||any(~isfinite(P.lb))||any(~isfinite(P.ub)),error('Finite nonnegative bounds required.');end
    if max_integer_residual(P.C)>opts.integrality_tol,error('Integer C required so epsilon=1 is exact.');end
    P.C=sparse(round(P.C));
    if isfield(P,'B')&&~isempty(P.B)&&nnz(P.B)>0,error('Boland (2017) is linear-only.');end
    if isfield(P,'d')&&numel(P.d)==n,P.d=double(P.d(:));elseif isfield(P,'U')&&numel(P.U)==n,P.d=double(P.U(:));else,error('Linear utility requires P.d.');end
    if ~isfield(P,'alpha')||isempty(P.alpha),P.alpha=0;end
end
function r=max_integer_residual(A),if isempty(A),r=0;else,v=full(double(A(:)));r=max(abs(v-round(v)));end,end

% =========================================================================
% METRICS / FINALIZATION / HELPERS
% =========================================================================
function Result=register_object_bound(Result,S)
    Result.num_ILP=Result.num_ILP+1;Result.num_find_lb_obj_ILP=Result.num_find_lb_obj_ILP+1;
    Result.num_object_bound_calls=Result.num_object_bound_calls+1;
    nb=field_num(S,'num_disjunction_binaries',0);ng=field_num(S,'num_disjunction_groups',0);
    Result.num_disjunctive_binaries=Result.num_disjunctive_binaries+nb;
    Result.num_disjunctive_sets=Result.num_disjunctive_sets+ng;
    if nb>0,Result.num_disjunctive_MILP=Result.num_disjunctive_MILP+1;end
    Result=accumulate(Result,S,'find_lb_obj');
end

function Result=accumulate(Result,S,kind)
    tt=field_num(S,'time',0);Result.solver_time_sec=Result.solver_time_sec+tt;
    Result.nodes_total=Result.nodes_total+field_num(S,'nodes',0);Result.num_solver_calls=Result.num_solver_calls+1;
    switch kind
        case 'preprocess',Result.preprocess_time_sec=Result.preprocess_time_sec+tt;
        case 'find_ndp',Result.find_ndp_time_sec=Result.find_ndp_time_sec+tt;
        case 'find_best',Result.find_best_time_sec=Result.find_best_time_sec+tt;
        case 'find_lb_obj',Result.find_lb_obj_time_sec=Result.find_lb_obj_time_sec+tt;
    end
end

function Result=finalize(Result,P,xu,fu,tStart,lastLower,queue)
    if nargin<6,lastLower=NaN;end;if nargin<7,queue=[];end
    if ~isempty(xu)
        Result.x=xu;Result.x_opt=xu;Result.X_opt=xu;Result.f_opt=utility_value(P,xu);Result.fval=Result.f_opt;
        Result.feasibility_residual=feasibility_residual(P,xu);
    end
    Result.paper_incumbent_upper_bound=fu;
    if strcmp(Result.status,'optimal')&&Result.optimality_verified&&~isempty(xu)
        Result.best_bound=Result.f_opt;Result.gap=0;Result.paper_global_lower_bound=-Result.f_opt;
    else
        vals=[];if isfinite(lastLower),vals(end+1)=lastLower;end %#ok<AGROW>
        if ~isempty(queue),vals=[vals [queue.fl]];end %#ok<AGROW>
        if isempty(vals),gl=NaN;else,gl=min(vals);end
        Result.paper_global_lower_bound=gl;if isfinite(gl),Result.best_bound=-gl;else,Result.best_bound=NaN;end
        if ~isempty(xu)&&isfinite(Result.best_bound),Result.gap=max(0,(Result.best_bound-Result.f_opt)/max(1,abs(Result.f_opt)));else,Result.gap=NaN;end
    end
    Result.time_sec=toc(tStart);Result.wall_time=Result.time_sec;Result.cpu=Result.time_sec;Result.cpu_time=Result.time_sec;
    Result.num_subproblems=Result.num_LP+Result.num_ILP;Result.n_lp=Result.num_LP;Result.n_ilp=Result.num_ILP;
    Result.n_subproblems=Result.num_subproblems;Result.n_efficiency_tests=0;
end

function R=empty_result()
    R=struct('method','Boland-2017','status','not_started','utility_type','linear','x',[],'fval',NaN, ...
        'x_opt',[],'X_opt',[],'f_opt',NaN,'time_sec',NaN,'wall_time',NaN,'cpu',NaN,'cpu_time',NaN, ...
        'solver_time_sec',0,'preprocess_time_sec',0,'find_ndp_time_sec',0,'find_best_time_sec',0, ...
        'find_lb_obj_time_sec',0,'iterations',0,'num_LP',0,'num_ILP',0,'num_MIQP',0,'num_subproblems',0, ...
        'num_solver_calls',0,'num_preprocess_LP',0,'num_find_ndp_ILP',0,'num_find_best_ILP',0, ...
        'num_find_lb_obj_ILP',0,'num_object_bound_calls',0,'num_disjunctive_MILP',0,'num_disjunctive_sets',0, ...
        'num_disjunctive_binaries',0,'num_objects_created',0,'num_objects_explored',0, ...
        'num_objects_pruned_infeasible',0,'num_objects_pruned_by_bound',0,'num_candidates',0, ...
        'num_nondominated_points_generated',0,'num_reused_efficient_points',0,'num_incumbent_improvements',0, ...
        'num_efficient_visited',0,'visited_points',[],'criterion_upper',[],'initial_paper_upper_bound',NaN, ...
        'paper_incumbent_upper_bound',NaN,'paper_global_lower_bound',NaN,'best_bound',NaN,'gap',NaN, ...
        'nodes_total',0,'feasibility_residual',NaN,'optimality_verified',false,'history',[],'error','', ...
        'n_lp',0,'n_ilp',0,'n_subproblems',0,'n_efficiency_tests',0);
end
function rec=empty_iteration_record(),rec=struct('iteration',0,'object_id',0,'lower_bound',NaN,'upper_bound',NaN,'object_bound_point',[],'nondominated_point',[],'efficient_point',[],'efficient_value',NaN,'reused_efficient',false,'children_generated',0,'stop_reason','');end
function f=f_value(P,x),f=double(-(P.d(:).'*x+P.alpha));end
function f=utility_value(P,x),f=double(P.d(:).'*x+P.alpha);end
function [x,ok,msg]=validated_integer_point(P,raw,opts,name),if isempty(raw),x=[];ok=false;msg=[name ' is empty.'];return;end;raw=double(raw(:));ir=max(abs(raw-round(raw)));if ir>opts.integrality_tol,x=[];ok=false;msg=sprintf('%s integrality residual %.3e.',name,ir);return;end;x=round(raw);fr=feasibility_residual(P,x);if fr>opts.feasibility_tol,ok=false;msg=sprintf('%s feasibility residual %.3e.',name,fr);return;end;ok=true;msg='';end
function r=feasibility_residual(P,x),r=max([0;norm(P.Aeq*x-P.beq,Inf);P.Aineq*x-P.bineq;P.lb-x;x-P.ub]);end
function X=append_unique_col(X,x),x=round(x(:));if isempty(X),X=x;elseif ~any(all(X==x,1)),X=[X x];end,end
function [rem,expired]=remaining_budget(opts,tStart),rem=opts.time_limit-toc(tStart);expired=rem<=0;rem=max(0.01,rem);end
function s=solver_status(prefix,S),txt=lower(field_text(S,'status',''));if contains(txt,'time'),s='time_limit';elseif contains(txt,'infeasible'),s=[prefix '_infeasible'];elseif isempty(txt),s=[prefix '_failure'];else,s=[prefix '_' regexprep(txt,'[^a-z0-9]+','_')];end,end
function v=field_num(S,f,d),if isstruct(S)&&isfield(S,f)&&~isempty(S.(f))&&(isnumeric(S.(f))||islogical(S.(f))),v=double(S.(f)(1));else,v=d;end,end
function t=field_text(S,f,d),if isstruct(S)&&isfield(S,f)&&~isempty(S.(f)),t=char(string(S.(f)));else,t=d;end,end
