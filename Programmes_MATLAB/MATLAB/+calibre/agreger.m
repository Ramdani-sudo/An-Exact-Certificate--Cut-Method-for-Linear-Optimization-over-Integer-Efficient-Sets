function [M,G,A,tests,duos,etat]=agreger(D,R)
% Aucune imputation des valeurs manquantes. Comparaisons sur paires valides.
T=D.T; N=height(T); J=numel(R); K=size(D.groups,1); assert(N==4*K*D.nr && J==N+4);

M=cell(J,36); perf=nan(J,4); present=false(J,1); erreurs=false(J,1);
opts=false(J,1); attente=false(J,1); conflits=false(J,1);
for i=find(~cellfun(@isempty,R))'
    r=R{i}; present(i)=true;
    if i<=N
        id=char(T.id(i)); dim=[T.n(i),T.m(i),T.p(i),T.replicate(i)];
        P=D.P{D.index(i)}; sig=char(T.problem_sha256(i)); factor=1;
        assert(strcmp(r.method,T.method(i)) && r.budget==D.limite);
    else
        P=D.alger; sig=D.algerHash; dim=[numel(P.d),numel(P.b),size(P.C,1),1]; id='Alger';
        factor=100; assert(strcmp(r.method,D.names(i-N)));
    end
    if ~isempty(r.x)
        assert(calibre.valide(P,r.x) && r.value==P.d'*r.x,'Decision incoherente a la mesure %d',i);
    end
    ok=strcmp(r.audit,'EFFICACE');
    attente(i)=strcmp(r.audit,'A_VERIFIER');
    erreurs(i)=strcmp(r.status,'ERROR') || ismember(string(r.audit),["DOMINEE","INVALIDE","ERREUR"]) || ...
        (ismember(string(r.status),["OPTIMAL","LATE_PROOF"]) && ~ok && ~attente(i));
    opts(i)=ok && strcmp(r.status,'OPTIMAL') && r.seconds<=r.budget;
    lb=NaN; gap=NaN; ratio=NaN; restricted=NaN; ub=r.ub;
    if erreurs(i), ub=NaN; end
    if ok && ~erreurs(i)
        lb=r.value; gap=ub-lb; ratio=gap/max(factor,abs(lb));
        if gap<0 || (opts(i)&&gap~=0), conflits(i)=true; end
    end
    if ~erreurs(i) && ~attente(i)
        restricted=r.budget; if opts(i), restricted=r.seconds; end
    end
    perf(i,:)=[restricted,double(opts(i)),r.calls,r.solved];
    x=''; z='';
    if ~isempty(r.x), x=mat2str(r.x'); z=mat2str((P.C*r.x)'); end
    M(i,:)=[{i,id},num2cell(dim),{r.method,r.status,r.audit,r.budget,r.seconds,restricted,r.calls,r.solved,...
        r.lp,r.retries,r.iterations,r.solverSeconds,lb/factor,ub/factor,gap/factor,ratio,r.auditSeconds,...
        r.auditCalls,double(r.auditReuse),x,z,r.phase,r.note,sig},num2cell(r.eccm),{r.starts,double(opts(i))}];
end
for start=1:4:J
    idx=start:start+3; idx=idx(present(idx));
    if isempty(idx), continue; end
    lb=[M{idx,19}]; ub=[M{idx,20}];
    if any(isfinite(lb)) && any(isfinite(ub)) && max(lb,[],'omitnan')>min(ub,[],'omitnan')+1e-8
        conflits(idx)=true;
    end
end
for i=find(conflits)'
    M{i,9}='CONFLIT'; M{i,36}=0; M{i,12}=NaN; perf(i,:)=NaN; opts(i)=false;
end
erreurs=erreurs|conflits;
A=M(N+1:end,:); A=A(present(N+1:end),:);
M=M(1:N,:); M=M(present(1:N),:);
G=cell(4*K,21); S=cell(4,10);
indices=zeros(D.nr,K,4);
for m=1:4
    q=T.method==D.names(m);
    for j=1:K
        ix=find(q & all([T.n T.m T.p]==D.groups(j,:),2));
        [~,order]=sort(T.replicate(ix)); indices(:,j,m)=ix(order);
        ix=ix(present(ix));
        inter=ix(~opts(ix)&~attente(ix)&~erreurs(ix)); proved=ix(opts(ix));
        G(4*(j-1)+m,:)=[num2cell(D.groups(j,:)),{char(D.names(m))},...
          num2cell([numel(ix),nnz(opts(ix)),nnz(attente(ix)),nnz(erreurs(ix)),...
          mean(perf(ix,1),'omitnan'),mean(perf(ix,3),'omitnan'),mean(perf(ix,4),'omitnan'),...
          sum(perf(ix,3),'omitnan'),sum(perf(ix,4),'omitnan'),...
          mean(perf(proved,1)),mean(perf(proved,3)),mean(perf(proved,4)),numel(inter),...
          mean(perf(inter,3)),mean(perf(inter,4)),nnz(cellfun(@(r)isempty(r.x),R(ix))),...
          nnz(cellfun(@(r)strcmp(r.status,'TIME_LIMIT'),R(ix)))])];
    end
    ix=find(q & present(1:N)); good=ix(~attente(ix)&~erreurs(ix));
    S(m,:)=[{char(D.names(m))},num2cell([numel(ix),nnz(opts(ix)),numel(good)-nnz(opts(ix)),...
        nnz(attente(ix)),nnz(erreurs(ix)),mean(perf(good,1)),sum(perf(ix,3),'omitnan'),sum(perf(ix,4),'omitnan'),...
        nnz(cellfun(@(r)strcmp(r.status,'TIME_LIMIT'),R(ix)))])];
end
tests={}; duos={};
valide=all(present(1:N)) && ~any(erreurs(1:N)|attente(1:N));
if valide && ~D.pilote
    [tests,duos]=calibre.statistiques(perf,indices,D.names,D.limite);
end
etat=struct('suivi',{S},'valides',valide,'conflits',nnz(conflits),'erreurs',nnz(erreurs),...
    'attente',nnz(attente),'n',nnz(present(1:N)),'alger',nnz(present(N+1:end)));
end
