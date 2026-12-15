function B=preparer_recherche(P,K,maitre,axe)
% Prefixes canoniques. Chaque decision s'ecrit de maniere unique comme
% K choix tries (dont des symboles vides de cout et de gain nuls).
n=numel(P.u); C=P.C; d=P.d'; s=sum(C,1);
if nargin>3
    f=(K*(max([d 0])-min([d 0]))+1)*C(axe,:)+d;
elseif maitre
    f=(K*max(s)+1)*d+s; % preference puis somme
else
    f=(K*(max([d 0])-min([d 0]))+1)*s+d; % somme puis preference
end
[v,perm]=sort([f 0],'descend');
A=[P.A zeros(numel(P.b),1)]; Z=[C zeros(size(C,1),1)]; D=[d 0];
r=K-1;
L=1:n+1;
for a=2:r
    first=L(end,:); len=n+2-first;
    q=repelem(1:numel(len),len);
    offset=cumsum([0 len(1:end-1)]);
    L=[L(:,q);first(q)+(0:numel(q)-1)-offset(q)];
end
% Majorant de chaque branche : le dernier indice autorise a un score
% qui ne peut exceder celui du dernier choix du prefixe.
cost=zeros(1,size(L,2)); score=cost;
for h=1:r
    j=L(h,:); cost=cost+A(1,perm(j)); score=score+v(j);
end
ok=cost<=P.b(1); L=L(:,ok); cost=cost(ok); score=score(ok);
[ub,idx]=sort(score+v(L(end,:)),'descend');
L=L(:,idx); J=reshape(perm(L),size(L)); Z0=Z(:,J(1,:));
for h=2:r, Z0=Z0+Z(:,J(h,:)); end
top=cummax(Z(:,perm),2,'reverse');
B=struct('ub',ub,'maxZ',Z0+top(:,L(end,:)),'score',score(idx),'v',v',...
    'cost',cost(idx),'J',J,'last',L(end,:),'perm',perm,'A',A,'Z',Z,...
    'D',D,'k',K,'ordre',(1:n+1)','maitre',maitre);
end
