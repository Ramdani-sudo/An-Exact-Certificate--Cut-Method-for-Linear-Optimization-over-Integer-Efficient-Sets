function ok=valide(P,x)
ok=numel(x)==numel(P.d) && all(isfinite(x)) && all(x==round(x)) ...
    && all(x>=0) && all(x<=P.u) && all(P.A*x<=P.b) && all(P.E*x==P.h);
end
