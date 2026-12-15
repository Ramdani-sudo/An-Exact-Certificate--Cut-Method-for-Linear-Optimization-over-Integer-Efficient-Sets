function g=intervalle(R,x,y)
% Norme minimale dans l'intervalle conforme. Au plus 2^(2K) choix pour K<=6.
% Cette minimisation exacte compte comme un sous-probleme.
R.check(); clock=tic; R.phase='ECCM-norme'; R.appels=R.appels+1;
P=R.P; v=y-x; J=find(v); H=abs(v(J))+1; t=0:prod(H)-1;
G=zeros(numel(J),numel(t));
for i=1:numel(J)
    G(i,:)=sign(v(J(i)))*mod(t,H(i)); t=floor(t/H(i));
end
A=P.A(:,J)*G; C=P.C(:,J)*G; av=P.A*v;
ok=all(A>=min(0,av) & A<=max(0,av),1) & all(C>=0 & C<=P.C*v,1) & sum(C,1)>=1;
f=sum(abs(G),1)+sum(abs(A),1)+sum(abs(C),1); f(~ok)=Inf;
[val,i]=min(f); assert(isfinite(val)); g=zeros(size(v)); g(J)=G(:,i);
R.check(); R.termines=R.termines+1; R.tempsSolveur=R.tempsSolveur+toc(clock);
end
