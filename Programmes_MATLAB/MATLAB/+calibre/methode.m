function out=methode(P,nom,limite)
% Resoudre max d'x sur les points efficaces de max Cx. Sortie avant audit.
assert(isscalar(limite)&&isfinite(limite)&&limite>0);
debut=tic;
P=calibre.normaliser(P); alger=isfield(P,'casAlger') && P.casAlger;
if alger
    original=P; [P,T,a]=calibre.reduire_alger(P);
end
R=calibre.Calcul(P,limite);
R.debut=debut;
note=''; status='OPTIMAL';
try
    switch char(nom)
        case 'ECCM', calibre.eccm(R);
        case 'Jorge', calibre.jorge(R);
        case 'Boland', calibre.boland(R);
        case 'O2ES', calibre.o2es(R);
        otherwise, error('calibre:nom','Methode inconnue');
    end
    R.check();
    assert(~isempty(R.x) && R.bas==P.d'*R.x && R.bas<=R.haut,'Fin sans solution efficace');
    R.haut=R.bas;
catch err
    if strcmp(err.identifier,'calibre:temps')
        status='TIME_LIMIT';
    else
        status='ERROR';
    end
    note=sprintf('%s, ligne %d. %s',err.stack(1).name,err.stack(1).line,err.message);
end
if alger && ~isempty(R.x)
    R.x=a+T*R.x;
    if ~calibre.valide(original,R.x) || original.d'*R.x~=R.bas
        status='ERROR'; note='Reconstruction du portefeuille impossible';
    end
end
t=toc(R.debut);
if strcmp(status,'OPTIMAL') && t>limite, status='LATE_PROOF'; end
v=R.bas; if ~isfinite(v), v=NaN; end
out=struct('method',char(nom),'status',status,'seconds',t,'budget',limite,'calls',R.appels,...
    'solved',R.termines,'lp',R.relaxations,'retries',R.reprises,'iterations',R.iterations,...
    'starts',R.rechauffes,'solverSeconds',R.tempsSolveur,'x',R.x,'value',v,'ub',R.haut,'phase',R.phase,'note',note,...
    'eccm',R.suivi,'audit','A_VERIFIER','auditSeconds',0,'auditCalls',0,'auditReuse',false);
out.renfort=R.renfort;
end
