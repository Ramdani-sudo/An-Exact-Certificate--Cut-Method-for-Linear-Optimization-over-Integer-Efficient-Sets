function boland(R)
% Boland, algorithme par objets. Negation des criteres pour les enveloppes.
P=R.P; Z=-P.C; p=R.p; vide=-inf(1,p);
% Algorithme 3, sections 4 et 5.2. Les maxima sont convertis en minima.
% Sur la grille C>=0, -Cx<=0 et x=0 atteint cette borne. Pas de LP inutile.
% Sinon le maximum sur la boite suffit pour une disjonction valide.
U=(max(Z,0)*P.u)';
root=struct('env',zeros(0,p),'guide',vide,'low',vide,'x',[],'ub',[]);
root.x=best(R,root,Z,U); assert(~isempty(root.x),'Probleme vide');
root.ub=P.d'*root.x; Q=root; archive=zeros(R.n,0);
while ~isempty(Q)
    R.check(); R.iterations=R.iterations+1;
    [v,j]=max([Q.ub]); obj=Q(j); Q(j)=[];
    R.borne(v);
    if v<=R.bas, return; end
    precedent=R.bas;
    x=obj.x; ix=find(all(P.C*archive>=P.C*x,1),1);
    if isempty(ix)
        w=R.projection(x);
        if all(P.C*w==P.C*x)
            y=x;
        else
            R.memoriser(w);
            if R.haut==R.bas, return; end
            if R.K>0
                % Cw est efficace. Cv>=Cw impose Cv=Cw. Le departage
                % lexicographique maximise deja d sur cette fibre.
                y=w;
            else
                % Ici R.projection maximise seulement la somme des criteres.
                W=R.modele(); W.A=[W.A;-P.C]; W.b=[W.b;-P.C*w]; W.start=w;
                y=R.resoudre(W,P.d,'Boland-fibre');
            end
        end
    else
        w=archive(:,ix); y=w;
    end
    if P.d'*y>precedent
        R.memoriser(y); archive(:,end+1)=y; %#ok<AGROW>
    end
    if v<=R.bas, return; end
    z=(Z*w)'; g=obj.guide; old=obj.low; E=obj.env;
    guide=any(isfinite(g)); stop=g;
    if ~guide
        stop=U;
        for k=find(sum(isfinite(E),2)==1)'
            j=isfinite(E(k,:)); stop(j)=min(stop(j),E(k,j));
        end
    end
    up=max(old,min(stop,z));
    if guide
        a=z; a(~(z>g & z>up))=-inf;
        b=g; b(~(z<g & g>up))=-inf;
        if any(isfinite(a)) && any(isfinite(b))
            keep=~(all(a<=E,2)|all(b<=E,2));
            son=root; son.env=unique([E(keep,:);a;b],'rows','stable'); son.low=up;
            son.x=best(R,son,Z,U);
            if ~isempty(son.x) && P.d'*son.x>R.bas
                son.ub=P.d'*son.x; Q(end+1)=son; %#ok<AGROW>
            end
        end
    end
    ng=up; ng(up<=old)=-inf;
    if any(isfinite(ng))
        son=root; son.env=E(~all(ng<=E,2),:); son.guide=ng; son.low=old;
        son.x=best(R,son,Z,U);
        if ~isempty(son.x) && P.d'*son.x>R.bas
            son.ub=P.d'*son.x; Q(end+1)=son; %#ok<AGROW>
        end
    end
end
assert(~isempty(R.x),'File epuisee sans solution efficace');
end
function x=best(R,obj,Z,U)
M=R.modele(); j=isfinite(obj.low);
M.A=[M.A;-Z(j,:)]; M.b=[M.b;-obj.low(j)'];
E=obj.env;
if any(isfinite(obj.guide)), E(end+1,:)=obj.guide; end
if R.K>0
    % Dans les coordonnees maximisees, -low est un plafond et chaque
    % ligne de E impose au moins une amelioration stricte de -E.
    x=calibre.chercher(R,R.master,[],[],-E',[],[],-obj.low');
    return
end
if ~isempty(E)
    [r,i]=find(isfinite(E)); q=numel(i); s=size(E,1);
    r=r(:); i=i(:); t=E(sub2ind(size(E),r,i)); t=t(:); u=reshape(U(i),[],1);
    M.A=[M.A sparse(size(M.A,1),q);Z(i,:) spdiags(u-t+1,0,q,q)];
    M.b=[M.b;u]; M.l=[M.l;zeros(q,1)]; M.u=[M.u;ones(q,1)];
    M.E=[M.E sparse(size(M.E,1),q);sparse(s,R.n) sparse(r,1:q,1,s,q)];
    M.h=[M.h;ones(s,1)];
end
% Rechercher seulement les ameliorations strictes de la meilleure valeur.
if isfinite(R.bas)
    M.A=[M.A;-R.P.d' sparse(1,numel(M.u)-R.n)]; M.b=[M.b;-R.bas-1];
end
x=R.resoudre(M,R.P.d,'Boland-objet',true);
end
