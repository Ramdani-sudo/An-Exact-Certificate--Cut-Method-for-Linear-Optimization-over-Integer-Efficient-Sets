function [A,b,Z]=enveloppe(R)
% Deux criteres entiers a maximiser. Coupes necessaires pour toute decision
% efficace. Les points auxiliaires doivent seulement etre realisables.
P=R.P; C=P.C; n=R.n;
A=zeros(0,n); b=zeros(0,1); Z=zeros(2,0);
if R.p~=2 || any(abs(C)*P.u>1e7) || n>120 || max(P.u)>1e8, return; end
% Eviter les debordements, y compris pour les candidats rejetes au controle.
if any(abs([P.A;P.E;C])*(P.u+1)>flintmax/8), return; end
V=zeros(n,2);
for j=1:2
    k=3-j; M=R.modele();
    u=R.resoudre(M,C(j,:)','ECCM-extreme');
    M.E=[M.E;C(j,:)]; M.h=[M.h;C(j,:)*u]; M.start=u;
    V(:,j)=R.resoudre(M,C(k,:)','ECCM-extreme-lex');
    R.memoriser(V(:,j));
end
B=C*V;
assert(B(1,1)>=B(1,2) && B(2,2)>=B(2,1));
A=-C; b=-min(B,[],2); Z=B;
% Les deux plages sont obtenues des optima lexicographiques, jamais du cas.
delta=abs(B(:,1)-B(:,2)); if any(delta==0), return; end
w=flipud(delta)/gcd(delta(1),delta(2)); f=w'*C;
if max(abs(f))>1e8 || abs(f)*P.u>1e11, return; end
% Echantillonner un segment. Aucun arrondi ne sert de certificat
% avant verification sur les contraintes et les bornes.
J=find(V(:,1)~=V(:,2)); k=numel(J);
if k<=12
    N=min([512,2*min(delta),floor(65536/2^k)]);
    t=(1:N-1); F=floor((V(:,1)*(N-t)+V(:,2)*t)/N);
    D=zeros(n,2^k);
    for j=1:k, D(J(j),:)=bitget(uint32(0:2^k-1),j); end
    X=reshape(reshape(F,n,1,[])+D,n,[]);
    ok=all(X>=0 & X<=P.u,1) & all(P.A*X<=P.b,1) & all(P.E*X==P.h,1);
    Z=[Z C*X(:,ok)];
    R.renfort.rounded=size(X,2); R.renfort.feasible=nnz(ok);
end
% Escalier des images temoins, abscisses decroissantes et ordonnees croissantes.
Z=sortrows(Z',[-1 -2])';
Z=Z(:,[true Z(2,2:end)>cummax(Z(2,1:end-1))]);
assert(isequal(Z(:,[1 end]),B));
% Toute image efficace egale un temoin ou depasse, sur chacun des
% axes, le seuil inferieur de deux temoins consecutifs (pas entier un).
coins=[Z(1,2:end);Z(2,1:end-1)]+1;
rhs=min(w'*[Z coins]);
A=[A;-f]; b=[b;-rhs];
R.renfort.extremes=B; R.renfort.w=w; R.renfort.rhs=rhs;
R.renfort.images=size(Z,2);
R.check();
end
