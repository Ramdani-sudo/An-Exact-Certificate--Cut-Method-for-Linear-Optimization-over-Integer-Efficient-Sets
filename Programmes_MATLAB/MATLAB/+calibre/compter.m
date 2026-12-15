function [nb,ecart,couches]=compter(A,b,C,K)
% Enumeration exacte, hors mesure. Aucune preference ni appel aux quatre codes.
% Une decision de somme h est une suite non decroissante de h indices.
% Tous les prefixes d'une decision realisable sont realisables puisque A>=0.
n=size(A,2); p=size(C,1);
assert(all(A(:)>=0) && min(A(1,:))>=20 && b(1)<20*(K+1) && all(b>=0));
ideal=zeros(p,1); somme=0; couches=zeros(1,K+1); couches(1)=1;
seq=zeros(0,1);
for h=1:K
    if h==1
        candidats=1:n;
    else
        deb=seq(end,:); taille=n+1-deb;
        parent=repelem(1:numel(deb),taille);
        offset=cumsum([0 taille(1:end-1)]);
        dernier=deb(parent)+(0:numel(parent)-1)-offset(parent);
        candidats=[seq(:,parent);dernier];
    end
    % Premier filtre sur le budget commun avant collecte des lignes locales.
    cout=zeros(1,size(candidats,2));
    for j=1:h, cout=cout+A(1,candidats(j,:)); end
    candidats=candidats(:,cout<=b(1));
    accepte=false(1,size(candidats,2));
    for j=1:4096:size(candidats,2)
        ix=j:min(j+4095,size(candidats,2)); X=candidats(:,ix);
        charge=A(2:end,X(1,:));
        for z=2:h, charge=charge+A(2:end,X(z,:)); end
        valide=all(charge<=b(2:end),1); accepte(ix)=valide;
        if ~any(valide), continue; end
        Y=C(:,X(1,valide));
        for z=2:h, Y=Y+C(:,X(z,valide)); end
        ideal=max(ideal,max(Y,[],2)); somme=max(somme,max(sum(Y,1)));
    end
    seq=candidats(:,accepte); couches(h+1)=size(seq,2);
    if isempty(seq), break; end
end
nb=sum(couches);
% L'ideal composante par composante est inaccessible ssi cet ecart est positif.
ecart=sum(ideal)-somme;
end
