function [tableau,erreurs]=qualite(D,R)
% Utiliser exclusivement apres les mesures chronometrees. Pas de reutilisation
% des valeurs de reference dans la resolution ou le decompte des preuves.
N=height(D.T); tableau=cell(N,12); erreurs=0;
for a=1:4:N
    ix=a:a+3; points=cellfun(@(r)r.x,R(ix),'UniformOutput',false);
    P=D.P{D.index(a)};
    [opt,libre,eff]=calibre.reference(P,D.T.K(a),D.T.cardinal(a),points);
    for j=1:4
        k=ix(j); r=R{k}; v=NaN; gap=NaN; frac=NaN;
        verdict='SANS_SOLUTION';
        if eff(j)==1
            v=r.value; gap=opt-v; frac=gap/max(1,abs(opt));
            verdict='EFFICACE';
        end
        preuve=ismember(string(r.status),["OPTIMAL","LATE_PROOF"]);
        conflit=eff(j)==0 || (strcmp(r.audit,'EFFICACE') && eff(j)~=1) || ...
            isnan(r.ub) || r.ub<opt || gap<0 || (preuve && (opt~=v || r.ub~=opt));
        if conflit, verdict='CONFLIT'; erreurs=erreurs+1; end
        tableau(k,:)=[{k,char(D.T.id(k)),r.method,r.status,verdict},...
            num2cell([opt v gap frac libre libre-opt r.ub])];
    end
    if mod(ix(4),144)==0, fprintf('Controle exhaustif hors mesure   %d/%d\n',ix(4)/4,N/4); end
end
end
