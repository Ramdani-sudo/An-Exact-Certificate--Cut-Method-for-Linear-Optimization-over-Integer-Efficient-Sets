function [P,info]=generer(s,n,m,p)
% Budget commun et ressources locales. Convention de maximisation.
% Le plafond concerne la famille de problemes, jamais le nombre de noeuds du solveur.
K=1;
while nchoosek(n+K+1,K+1)<=1000000, K=K+1; end
assert(K>=3 && K<=6 && nchoosek(n+K,K)<=1e6);
cible=round(n*m/4); local=cible-n;
assert(local>=2*(m-1) && local<=n*(m-1));
rejMasque=0; rejVolume=0; rejIdeal=0;
while true
    % Support local uniforme conditionne sur au moins deux termes par ligne.
    mask=false(m-1,n); mask(randperm(s,(m-1)*n,local))=true;
    if any(sum(mask,2)<2), rejMasque=rejMasque+1; continue; end
    A=zeros(m,n); A(1,:)=randi(s,[20 30],1,n);
    G=zeros(m-1,n); G(mask)=randi(s,[1 30],local,1); A(2:end,:)=G;
    b=[20*K+randi(s,[10 19]);randi(s,[60 min(80,30*K-1)],m-1,1)];
    C=randi(s,[0 10],p,n);
    [nb,ecart,couches]=calibre.compter(A,b,C,K);
    assert(nb>=nchoosek(n+2,2) && nb<=nchoosek(n+K,K));
    if nb<1000 || ~any(couches(4:end)), rejVolume=rejVolume+1; continue; end
    if ecart==0, rejIdeal=rejIdeal+1; continue; end
    break
end
% La preference est tiree apres acceptation, sans aucun test sur son optimum.
d=randi(s,[-5 10],n,1);
u=min(floor(b./A),[],1)';
P=calibre.normaliser(struct('A',A,'b',b,'C',C,'d',d,'u',u,'E',[],'h',[]));
assert(nnz(A)==cible && all(isfinite(u)) && all(u>=2) && all(u<=K));
assert(calibre.valide(P,zeros(n,1)) && all(all(A.*u'<=b)));
assert(all(any(A.*(u'+1)>b,1)) && ecart>0);
info=[K b(1) nchoosek(n+K,K) nb ecart rejMasque rejVolume rejIdeal];
end
