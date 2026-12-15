function x=chercher(R,B,target,pool,images,W,h,hi,cutoff)
% Optimisation exacte par separation et evaluation des derniers choix.
% Le maitre applique les signatures et les coupes d'images. Une projection
% ignore TOUTES les coupes du maitre et respecte exclusivement sa cible.
R.check(); start=tic; R.appels=R.appels+1; P=R.P; n=R.n;
if nargin<8, hi=[]; end
if nargin<9
    if B.maitre, cutoff=R.bas+1; else, cutoff=-inf; end
end
if B.maitre
    R.phase='maitre';
    if isempty(target), idx=1:numel(B.ub); else, idx=find(all(B.maxZ>=target,1)); end
    best=cutoff*(B.k*max(sum(B.Z,1))+1)-1;
else
    R.phase='projection'; best=-inf;
    if isempty(target), idx=1:numel(B.ub); R.phase='initialisation ou borne';
    else, idx=find(all(B.maxZ>=target,1)); end
end
x=[]; k=B.k; nn=0; raw=0; tested=0; removed=0; ag=0;
% Chaque bloc borne la memoire, sans supprimer d'extension admissible.
step=max(4,floor(4096/(n+1)));
for first=1:step:numel(idx)
    if B.ub(idx(first))<=best, break; end
    R.check(); g=idx(first:min(first+step-1,numel(idx)));
    g=g(B.ub(g)>best); nn=nn+numel(g);
    mask=(B.ordre>=B.last(g)) & (B.v+B.score(g)>best) & ...
        (B.A(1,B.perm)'+B.cost(g)<=P.b(1));
    [fin,par]=find(mask); if isempty(fin),continue;end
    parents=reshape(g(par),1,[]); last=reshape(B.perm(fin),1,[]);
    J=[B.J(:,parents);last]; raw=raw+size(J,2);
    Z=B.Z(:,J(1,:)); d=B.D(J(1,:));
    for i=2:k, Z=Z+B.Z(:,J(i,:)); d=d+B.D(J(i,:)); end
    ok=d>=cutoff;
    if ~isempty(target),ok=ok & all(Z>=target,1);end
    if ~isempty(hi),ok=ok & all(Z<=hi,1);end
    if B.maitre
        for i=1:size(images,2), ok=ok & any(Z>images(:,i),1); end
        if ~isempty(W)
            total=sum(Z,1); ag=ag+nnz(ok & total<h); ok=ok & total>=h;
            % w peut ne pas etre efficace. Une egalite avec w reste admise.
        end
    end
    if ~any(ok), continue; end
    id=find(ok); scores=B.score(parents(id))+reshape(B.v(fin(id)),1,[]);
    [scores,order]=sort(scores,'descend'); id=id(order);
    for j=1:numel(id)
        if scores(j)<=best, break; end
        q=J(:,id(j)); load0=sum(B.A(:,q),2);
        if any(load0>P.b),continue;end
        v=accumarray(q,1,[n+1,1]); v=v(1:n);
        if any(v>P.u), continue;end
        if B.maitre && ~isempty(pool) && any(all(pool<=[v;P.b-load0]',2)), continue; end
        if B.maitre && ~isempty(W)
            tested=tested+1; z=Z(:,id(j));
            if any(all(W>=z,1) & any(W>z,1))
                removed=removed+1; continue
            end
        end
        x=v; best=scores(j); break
    end
end
if ~isempty(x),assert(calibre.valide(P,x));end
assert(B.maitre || ~isempty(x),'Projection vide');
R.check(); R.termines=R.termines+1; R.tempsSolveur=R.tempsSolveur+toc(start);
R.renfort.work=R.renfort.work+[nn raw tested removed ag];
end
