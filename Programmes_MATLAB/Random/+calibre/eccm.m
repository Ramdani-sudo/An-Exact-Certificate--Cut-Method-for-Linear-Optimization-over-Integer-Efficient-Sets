function eccm(R,actif,rapide)
if nargin<2, actif=true; end
if nargin<3, rapide=true; end
% ECCM packed. Bornes structurelles, seuils partages, reduction conforme.
P=R.P; n=R.n;
K=R.K; W0=zeros(R.p,0); h0=-inf;
R.renfort=struct('K',K,'work',zeros(1,5),'stats',zeros(1,5));
Ac=zeros(0,n); bc=zeros(0,1);
if actif && R.p==2
    [Ac,bc]=calibre.enveloppe(R);
end
pos=all(P.A>=0,2);
imp=any(P.A(pos,:)>0 & P.A(pos,:).*(P.u'+1)>P.b(pos),1);
I=eye(n); P.A=[P.A;I(~imp,:)]; P.b=[P.b;P.u(~imp)]; R.P=P;
pool=zeros(0,n+numel(P.b));
if K>0
    proj=R.proj; master=R.master;
    % Ancrage differe. Un premier maitre libre et sa projection peuvent
    % suffire. Aucune coupe heuristique ne precede cette preuve.
    images=zeros(R.p,0);
else
    S=courts(P);
    for i=find(sum(S>0,2)<=2)'
        pool=garder(pool,S(i,:));
    end
    y=calibre.lexico(R,R.modele(),'ECCM-ancrage');
    R.memoriser(y); images=P.C*y;
end
if K==0 && actif && R.p>=3 && R.p<=12 && R.bas<R.haut && max(P.u)<1e8 && ...
        max(abs([P.C(:);P.A(:);P.E(:)]))<1e8 && sum(abs(P.C)*P.u)<1e11
    [W0,h0,R.renfort.stats]=calibre.temoins(P,y,K);
    if K==0 && h0>sum(min(P.C,0)*P.u)
        Ac=-sum(P.C,1); bc=-h0;
    end
end
while R.bas<R.haut
    R.check(); R.iterations=R.iterations+1;
    if K>0
        x=calibre.chercher(R,master,[],pool,images,W0,h0);
    else
    M=maitre(R,pool,images);
    % Ces coupes sont necessaires sur E. Ne pas les ajouter au probleme
    % temoin, a la projection ou aux lignes des signatures structurelles.
    if ~isempty(bc)
        M.A=[M.A;Ac sparse(size(Ac,1),numel(M.u)-n)]; M.b=[M.b;bc];
    end
    x=R.resoudre(M,P.d,'ECCM-maitre',true);
    end
    if isempty(x), return; end
    R.borne(P.d'*x);
    if K>0
        y=calibre.chercher(R,proj,P.C*x,[],[],[],[]);
    else
        W=R.modele(); W.A=[W.A;-P.C]; W.b=[W.b;-P.C*x]; W.start=x;
        y=calibre.lexico(R,W,'ECCM-projection');
    end
    R.memoriser(y);
    if R.bas==R.haut, return; end
    if actif && K>0 && R.iterations==1
        [W0,h0,R.renfort.stats]=calibre.temoins(P,y,K);
    end
    assert(all(P.C*y>=P.C*x) && any(P.C*y>P.C*x),'Image inattendue');
    images(:,end+1)=P.C*y; %#ok<AGROW>
    cap=[x;P.b-P.A*x]';
    if K>0
        S=court_applicable(P,x);
        j=find(~isempty(S),1);
    else
        j=find(all(S<=cap,2),1);
    end
    if ~isempty(j)
        sig=S(j,:); R.suivi(1)=R.suivi(1)+1;
    else
        g=rayon(P,y-x);
        if isempty(g)
            if K>0, g=calibre.intervalle(R,x,y); else, g=conforme(R,x,y); end
            R.suivi(3)=R.suivi(3)+1;
        else
            R.suivi(2)=R.suivi(2)+1;
        end
        assert(calibre.valide(P,x+g) && all(P.C*g>=0) && any(P.C*g>0),'Certificat invalide');
        sig=max(0,[-g;P.A*g])';
    end
    pool=garder(pool,sig);
    assert(any(all(pool<=cap,2)),'Absence de coupe applicable');
    R.suivi(4)=max(R.suivi(4),size(pool,1));
end
end

function s=court_applicable(P,x)
% Cas A,C>=0. Une unite ajoutable ou un echange -e_i+e_j sont
% recherches seulement sur le support du candidat courant.
s=[]; n=numel(x); b=P.b-P.A*x;
j=find(any(P.C>0,1) & all(P.A<=b,1),1);
if ~isempty(j)
    s=[zeros(1,n) P.A(:,j)'];return
end
for i=find(x>0)'
    k=find(all(P.C>=P.C(:,i),1) & any(P.C>P.C(:,i),1) & ...
        all(P.A<=b+P.A(:,i),1) & any(P.A>0 & P.A(:,i)>0,1),1);
    if ~isempty(k)
        % Un coefficient de ressource commun strictement positif
        % interdit la decomposition conforme en deux unites.
        s=[zeros(1,n) max(P.A(:,k)-P.A(:,i),0)']; s(i)=1;return
    end
end
end

function S=courts(P)
n=numel(P.d); U=[eye(n);-eye(n)];
F=U*P.C'; T=[U -U*P.A' F];
G=U(all(F>=0,2)&any(F>0,2),:);
[j,i]=find(tril(true(2*n),-1)); z=F(i,:)+F(j,:);
ok=all(z>=0,2)&any(z>0,2); i=i(ok); j=j(ok);
% Traitement par blocs pour limiter la memoire.
parts=cell(1,ceil(numel(i)/1024));
for k=1:numel(parts)
    h=(k-1)*1024+1:min(k*1024,numel(i));
    bad=any(T(i(h),:).*T(j(h),:)<0,2);
    a=i(h); b=j(h); parts{k}=U(a(bad),:)+U(b(bad),:);
end
if ~isempty(parts), G=[G;vertcat(parts{:})]; end
if ~isempty(P.E), G=G(all(G*P.E'==0,2),:); end
S=max(0,[-G G*P.A']);
if isempty(G), return; end
assert(all(any(S>0,2)),'Direction de recession');
[~,idx]=sortrows([sum(abs(G),2),sum(S>0,2),sum(S,2)]);
S=unique(S(idx,:),'rows','stable');
end

function pool=garder(pool,s)
if any(all(pool<=s,2)), return; end
pool=[pool(~all(s<=pool,2),:);s];
end

function d=diviseur(a)
d=0;
for w=abs(a(:))'
    d=gcd(d,w);
    if d==1, break; end
end
d=max(1,d);
end

function g=rayon(P,g)
J=find(g); g=g/diviseur(g);
if numel(J)==1, return; end
B=[P.E;P.A(P.A*g==0,:);P.C(P.C*g==0,:)]; B=mod(B(:,J),1009);
r=0;
for j=1:numel(J)
    ix=find(B(r+1:end,j),1);
    if isempty(ix), continue; end
    k=r+ix; r=r+1; B([r k],:)=B([k r],:);
    [~,iv]=gcd(B(r,j),1009); B(r,:)=mod(iv*B(r,:),1009);
    B(r+1:end,:)=mod(B(r+1:end,:)-B(r+1:end,j)*B(r,:),1009);
    if r==numel(J)-1, return; end
end
g=[];
end

function h=conforme(R,x,y)
P=R.P; W=R.modele(); A=P.A; C=P.C; g=y-x;
W.l=min(x,y); W.u=max(x,y); W.start=y;
W.A=[W.A;A;-A;C;-C;-sum(C,1)];
W.b=[W.b;max(A*x,A*y);-min(A*x,A*y);C*y;-C*x;-sum(C*x)-1];
cost=sign(g)+A'*sign(A*g)+sum(C,1)';
h=R.resoudre(W,-cost,'ECCM-norme')-x;
z=[h;-A*h;C*h]; ref=[g;-A*g;C*g];
assert(all(z.*ref>=0) && all(abs(z)<=abs(ref)) && cost'*h==sum(abs(z)),'Norme invalide');
end

function M=maitre(R,pool,images)
P=R.P; n=R.n; A=P.A; b=P.b; M=R.modele();
M.A=[M.A;-P.d']; M.b=[M.b;-R.bas-1];
unit=sum(pool>0,2)==1;
for k=find(unit)'
    j=find(pool(k,:)); v=pool(k,j);
    if j<=n
        M.u(j)=min(M.u(j),v-1);
    else
        M.A=[M.A;-A(j-n,:)]; M.b=[M.b;-b(j-n)+v-1];
    end
end
u=M.u; low=min(A,0)*u; top=max(A,0)*u;
% Un binaire par paire (ligne, seuil), reutilise dans toutes les clauses.
% Assembler une seule matrice creuse pour le bloc entier des certificats.
% Les cellules memorisent les litteraux de chaque clause encore active.
clausesCert=cell(nnz(~unit),1); eligibles=0;
for k=find(~unit)'
    L=zeros(0,2); satisfied=false;
    for j=find(pool(k,:))
        v=pool(k,j);
        if j<=n
            t=v-1;
            if u(j)<=t, satisfied=true; break; end
        else
            i=j-n; d=diviseur(A(i,:)); t=ceil((b(i)-v+1)/d)*d;
            if low(i)>=t, satisfied=true; break; end
            if top(i)<t, continue; end
        end
        L(end+1,:)=[j t]; %#ok<AGROW>
    end
    if satisfied, continue; end
    assert(~isempty(L),'Clause impossible');
    eligibles=eligibles+1; clausesCert{eligibles}=L;
end
if eligibles>0
    CC=clausesCert(1:eligibles); longueurs=cellfun(@(v)size(v,1),CC);
    simple=find(longueurs==1);
    if ~isempty(simple)
        Q=vertcat(CC{simple}); j=Q(:,1); t=Q(:,2);
        F=sparse(numel(j),n); rhs=t; w=find(j<=n); a=find(j>n);
        F=F+sparse(w,j(w),1,numel(j),n);
        if ~isempty(a), F(a,:)=-A(j(a)-n,:); rhs(a)=-t(a); end
        M.A=[M.A;F]; M.b=[M.b;rhs];
    end
    plusieurs=longueurs>1;
    if any(plusieurs)
        [L,~,code]=unique(vertcat(CC{plusieurs}),'rows','stable');
        q=size(L,1); j=L(:,1); t=L(:,2); fixe=find(j<=n); reste=find(j>n);
        F=sparse(fixe,j(fixe),1,q,n); rhs=zeros(q,1); diagM=rhs;
        rhs(fixe)=u(j(fixe)); diagM(fixe)=rhs(fixe)-t(fixe);
        if ~isempty(reste)
            a=j(reste)-n; F(reste,:)=-A(a,:); rhs(reste)=-low(a);
            diagM(reste)=t(reste)-low(a);
        end
        nc=nnz(plusieurs);
        lignes=repelem((1:nc)',longueurs(plusieurs));
        M.A=[M.A sparse(size(M.A,1),q); F spdiags(diagM,0,q,q);...
             sparse(nc,n) sparse(lignes(:),code,-1,nc,q)];
        M.b=[M.b;rhs;-ones(nc,1)];
        M.u=[M.u;ones(q,1)]; M.l=[M.l;zeros(q,1)];
    end
end
lo=min(P.C,0)*u; hi=max(P.C,0)*u;
Z=images(:,all(images>=lo,1)); count=size(Z,2);
clauses=sparse(count,numel(M.u));
for i=1:R.p
    a=P.C(i,:); step=diviseur(a);
    target=(floor(Z(i,:)/step)+1)*step;
    thresholds=unique(target(target<=hi(i)));
    q=numel(thresholds);
    if ~q, continue; end
    k=numel(M.u);
    M.u=[M.u;ones(q,1)]; M.l=[M.l;zeros(q,1)];
    H=diff(speye(q),1,1);
    M.A=[M.A sparse(size(M.A,1),q); -a sparse(1,k-n) diff([lo(i) thresholds(:)']); ...
        sparse(q-1,k) H];
    M.b=[M.b;-lo(i);zeros(q-1,1)];
    [ok,index]=ismember(target,thresholds);
    clauses=[clauses sparse(find(ok),index(ok),-1,count,q)]; %#ok<AGROW>
end
M.A=[M.A;clauses]; M.b=[M.b;-ones(count,1)];
end
