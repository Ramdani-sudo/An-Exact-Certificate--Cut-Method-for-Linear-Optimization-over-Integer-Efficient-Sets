function jorge(R)
% Relaxation, test d'efficacite, meilleur point de la fibre, coupe du coin.
P=R.P; C=P.C; M=R.modele(); lo=min(C,0)*P.u;
while true
    R.check(); R.iterations=R.iterations+1;
    x=R.resoudre(M,P.d,'Jorge-maitre',true);
    if isempty(x), assert(~isempty(R.x),'Maitre vide'); return; end
    R.borne(P.d'*x);
    if R.haut<=R.bas, return; end
    y=R.projection(x); z=C*y;
    if all(z==C*x), R.memoriser(x); return; end
    % Conserver le point deja efficace meme si la recherche sur la fibre expire.
    R.memoriser(y);
    if R.haut==R.bas, return; end
    W=R.modele(); W.E=[W.E;C]; W.h=[W.h;z]; W.start=y;
    R.memoriser(R.resoudre(W,P.d,'Jorge-fibre'));
    if R.haut==R.bas, return; end
    % La coupe du coin de Jorge est conservee. On elimine aussi d'x<=l.
    if R.iterations==1
        M.A=[M.A;-P.d']; M.b=[M.b;-R.bas-1]; pos=length(M.b);
    else
        M.b(pos)=-R.bas-1;
    end
    k=length(M.u); p=R.p;
    M.A=[M.A sparse(size(M.A,1),p);-C sparse(p,k-R.n) spdiags(z+1-lo,0,p,p);...
        sparse(1,k) -ones(1,p)];
    M.b=[M.b;-lo;-1]; M.l=[M.l;zeros(p,1)]; M.u=[M.u;ones(p,1)];
end
end
