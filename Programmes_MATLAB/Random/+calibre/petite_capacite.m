function K=petite_capacite(P)
% Test structurel independant du nom de l'instance et de la methode.
K=0; n=numel(P.u); p=size(P.C,1);
if p<3 || p>12 || isempty(P.A) || ~isempty(P.E) || n>500 || ...
        any(P.A(:)<0) || any(P.b<0) || any(P.C(:)<0) || any(P.A(1,:)<=0) || ...
        max([P.A(:);P.b;P.u])>=1e8 || max(abs([P.d;P.C(:)]))>1e5,return;end
if any(P.u~=min(floor(P.b./P.A),[],1)'),return;end
v=floor(P.b(1)/min(P.A(1,:)));
if v>=2 && v<=6 && nchoosek(n+v,v)<=1000000,K=v;end
end
