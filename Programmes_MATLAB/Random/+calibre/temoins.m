function [W,h,info]=temoins(P,y,K)
% Orthants de dominance en p dimensions. Aucune image externe ne sert de donnee.
% Toute image admissible (meme inefficace) exclut les images strictement
% dominees. Conserver l'egalite est indispensable pour les ex aequo.
C=P.C; p=size(C,1); n=numel(y); Y=y;
if K>0
    % Mises en sac simultanees en directions deterministes : axes, paires
    % et combinaisons. Les essais ne sont pas des maximisations exactes.
    [s,t]=find(triu(true(p),1)); I=eye(p);
    weights=[I I(:,s)+I(:,t) ones(p,1) 1+mod((1:p)'*(1:64)+...
        (1:p)'.^2*floor((1:64)/7)+floor((1:p)'*(1:64).^2/5),23)];
    G=C'*weights;
    [~,ord]=sort([G G./P.A(1,:)' G+max(0,P.d)*sum(weights,1)/2],'descend');
    q=size(ord,2); X=zeros(n,q); B=repmat(P.b,1,q);
    for i=1:n
        j=ord(i,:); a=P.A(:,j);
        k=min(floor(B./a),[],1); k=min(k,reshape(P.u(j),1,[]));
        ix=j+(0:q-1)*n; X(ix)=k; B=B-a.*k;
        if max(B(1,:))<min(P.A(1,:)), break; end
    end
    % 0/0 est ignore par min(...,'omitnan') par defaut. Verifier aussi les
    % capacites pour toutes les propositions avant de les utiliser.
    ok=all(X>=0 & X<=P.u,1)&all(P.A*X<=P.b,1)&all(P.E*X==P.h,1);
    Y=[Y X(:,ok)];
else
    % Cas general : deplacements unitaires autour d'une projection.
    % Aucun plafond a priori sur la somme des variables n'est suppose.
    J=1:min(128,n); D=zeros(n,numel(J)); D(sub2ind(size(D),J,1:numel(J)))=1;
    X=[y+D y-D];
    Y=[y X(:,all(X>=0 & X<=P.u,1)&all(P.A*X<=P.b,1)&all(P.E*X==P.h,1))];
end
Z=unique((C*Y)','rows')'; [~,ix]=sort(sum(Z,1),'descend'); Z=Z(:,ix);
W=zeros(p,0);
for i=1:size(Z,2)
    if ~any(all(W>=Z(:,i),1)), W(:,end+1)=Z(:,i); end %#ok<AGROW>
end
% Coins inferieurs a d'une union de boites d'images. Une boite touchee
% par w est remplacee par [w,H] (egalite) et p boites a_i>=w_i+1.
% Si le plafond de memoire est atteint on garde l'union PRECEDENTE.
% On n'elimine donc jamais une boite sur le seul critere de la taille.
L=min(C,0)*P.u; H=max(C,0)*P.u;
if K>0, H=min(H,K*max(C,[],2)); end
D=L; used=0;
for j=1:min(size(W,2),24)
    w=W(:,j); hit=all(D<=w,1);
    if any(hit)
        E=D(:,hit); B=[D(:,~hit) w];
        for i=1:p
            if w(i)<H(i)
                T=E; T(i,:)=w(i)+1; B=[B T]; %#ok<AGROW>
            end
        end
        B=unique(B','rows')';
        if size(B,2)>384, break; end
        D=B;
    end
    used=j;
end
% Les poids unitaires donnent une coupe agregee valable pour chaque
% decision efficace. Les tests d'orthant conservent toute leur force.
h=min(sum(D,1));
info=[size(Y,2) size(W,2) used size(D,2) h];
end
