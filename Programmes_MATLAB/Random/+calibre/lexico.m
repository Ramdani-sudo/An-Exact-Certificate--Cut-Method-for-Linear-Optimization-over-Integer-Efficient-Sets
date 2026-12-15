function x=lexico(R,M,tag)
% Priorite stricte a la somme des criteres, puis a la preference.
P=R.P; c=sum(P.C,1)'; a=abs(P.d)'*P.u+1; f=a*c+P.d;
if max(abs(f))<=1e8 && abs(f)'*P.u<=1e11
    x=R.resoudre(M,f,tag);
else
    w=R.resoudre(M,c,[tag '-somme']);
    M.E=[M.E;c']; M.h=[M.h;c'*w]; M.start=w;
    x=R.resoudre(M,P.d,[tag '-fibre']);
end
end
