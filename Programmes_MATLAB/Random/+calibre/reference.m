function [opt,libre,eff,temoin]=reference(P,K,nb,points)
% Calcul independant, sans solveur. Aucun resultat transmis aux methodes.
% Chaque vecteur de somme <= K a une ecriture unique a K indices, en
% completant sa liste triee par des zeros. On genere ces listes d'un coup.
n=numel(P.d); p=size(P.C,1);
assert(isempty(P.E) && all(P.A(:)>=0) && all(P.b>=0) && ...
    min(P.A(1,:))*(K+1)>P.b(1) && nchoosek(n+K,K)<=1e6);
assert(all(P.u==min(floor(P.b./P.A),[],1)'));
A=[zeros(numel(P.b),1) P.A]; C=[zeros(p+1,1) [P.C;P.d']];
I=nchoosek(1:n+K,K)-(0:K-1);
I=I(sum(reshape(A(1,I(:)),size(I)),2)<=P.b(1),:);
Y=zeros(p+1,nb); J=zeros(K,nb); t=0;
for a=1:2048:size(I,1)
    L=I(a:min(a+2047,size(I,1)),:)'; W=A(:,L(1,:));
    for h=2:K, W=W+A(:,L(h,:)); end
    L=L(:,all(W<=P.b,1)); q=size(L,2); if q==0, continue; end
    Z=C(:,L(1,:)); for h=2:K, Z=Z+C(:,L(h,:)); end
    ix=t+(1:q); Y(:,ix)=Z; J(:,ix)=L; t=t+q;
end
assert(t==nb,'Le comptage independant differe de celui du plan.');
% Premier candidat non domine dans l'ordre decroissant de la preference.
% A preference egale, essayer d'abord les plus grandes sommes de criteres.
Z=Y(1:p,:); v=Y(end,:); somme=sum(Z,1);
[~,idx]=sortrows([v' somme'],[-1 -2]); libre=v(idx(1));
while true
    i=idx(1);
    [oui,w]=domine(Z,somme,Z(:,i));
    if ~oui, break; end
    % Le meme temoin elimine toutes les images qu'il domine strictement.
    % Les points d'image identique au temoin restent en lice.
    elim=somme(idx)<somme(w);
    for h=1:p
        elim=elim & Z(h,idx)<=Z(h,w);
    end
    assert(elim(1)); idx(elim)=[];
end
opt=v(i);
xx=accumarray(J(:,i),1,[n+1 1]); temoin=xx(2:end);
assert(calibre.valide(P,temoin) && opt==P.d'*temoin && isequal(P.C*temoin,Z(:,i)));
eff=nan(numel(points),1);
for j=1:numel(points)
    x=points{j};
    if ~isempty(x)
        assert(calibre.valide(P,x)); eff(j)=~domine(Z,somme,P.C*x);
    end
end
end

function [oui,w]=domine(Z,somme,z)
% Une stricte amelioration d'au moins une composante augmente la somme.
ix=find(somme>sum(z));
[~,ordre]=sort(z,'descend');
for h=1:numel(ordre)
    if isempty(ix), break; end
    k=ordre(h); ix=ix(Z(k,ix)>=z(k));
end
oui=~isempty(ix); w=[];
if oui && nargout>1
    [~,j]=max(somme(ix)); w=ix(j);
end
end
