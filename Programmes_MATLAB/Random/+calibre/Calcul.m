classdef Calcul < handle
    % Un chronometre par methode. Tous les objectifs sont maximises.
    properties
        P; n; p; debut; limite; mip; lp
        x=[]; bas=-Inf; haut; appels=0; termines=0; relaxations=0
        iterations=0; tempsSolveur=0; reprises=0; phase='initialisation'
        suivi=zeros(1,4); rechauffes=0
        tracer=false; trace={}; renfort=struct()
        K=0; master=[]; proj=[]
    end
    methods
        function R=Calcul(P,limite)
            R.debut=tic; R.limite=limite; R.P=P;
            R.n=numel(P.d); R.p=size(P.C,1); R.haut=majorant(P);
            R.mip=optimoptions('intlinprog','Display','off','RelativeGapTolerance',0,...
                'AbsoluteGapTolerance',0.25,'ConstraintTolerance',1e-7,'IntegerTolerance',1e-6,...
                'LPOptimalityTolerance',1e-7,'IntegerPreprocess','none');
            R.lp=optimoptions('linprog','Display','off','Algorithm','dual-simplex',...
                'ConstraintTolerance',1e-8,'OptimalityTolerance',1e-8);
        end
        function check(R)
            if toc(R.debut)>=R.limite
                error('calibre:temps','Budget atteint');
            end
        end
        function M=modele(R)
            P0=R.P;
            M=struct('A',sparse(P0.A),'b',P0.b,'E',sparse(P0.E),'h',P0.h,...
                'l',zeros(R.n,1),'u',P0.u);
        end
        function borne(R,u)
            R.check();
            R.haut=min(R.haut,max(R.bas,u));
        end
        function memoriser(R,x0)
            R.check();
            assert(calibre.valide(R.P,x0),'Decision irrecevable');
            v=R.P.d'*x0;
            assert(v<=R.haut,'Bornes incoherentes');
            if v>R.bas
                R.x=x0; R.bas=v;
            end
        end
        function y=projection(R,x0)
            if R.K>0
                y=calibre.chercher(R,R.proj,R.P.C*x0,[],[],[],[]);
                return
            end
            M=R.modele(); C=R.P.C;
            M.A=[M.A;-C]; M.b=[M.b;-C*x0];
            M.start=x0; y=R.resoudre(M,sum(C,1)','efficacite');
            assert(all(C*y>=C*x0),'Projection invalide');
        end
        function x0=resoudre(R,M,c,tag,videOK,relax)
            if nargin<5, videOK=false; end
            if nargin<6, relax=false; end
            R.phase=tag;
            nvar=numel(M.u);
            f=[-c(:);zeros(nvar-numel(c),1)];
            M.A=[M.A sparse(size(M.A,1),nvar-size(M.A,2))];
            M.E=[M.E sparse(size(M.E,1),nvar-size(M.E,2))];
            % Tous les objectifs entiers ont un pas d'au moins 1. Au plus 0.25 d'ecart absolu.
            assert(relax || (all(f==round(f)) && abs(f)'*max(abs(M.l),abs(M.u))<flintmax/4),'Objectif mal calibre');
            depart=[];
            if ~relax && isfield(M,'start')
                depart=M.start(:);
                if numel(depart)~=nvar || ~all(isfinite(depart)) || any(depart~=round(depart)) || ...
                   any(depart<M.l) || any(depart>M.u) || any(M.A*depart>M.b) || any(M.E*depart~=M.h)
                    depart=[];
                end
            end
            for essai=1:2
                R.check();
                if relax
                    o=R.lp;
                else
                    o=R.mip;
                    if essai==2
                        depart=[]; o.AbsoluteGapTolerance=0;
                    end
                end
                reste=R.limite-toc(R.debut);
                if reste<1e-5, error('calibre:temps','Budget atteint'); end
                o.MaxTime=reste;
                R.check(); R.appels=R.appels+1; debutAppel=tic;
                if relax
                    R.relaxations=R.relaxations+1;
                    [z,~,flag,info]=linprog(f,M.A,M.b,M.E,M.h,M.l,M.u,o);
                else
                    if ~isempty(depart), R.rechauffes=R.rechauffes+1; end
                    [z,~,flag,info]=intlinprog(f,1:nvar,M.A,M.b,M.E,M.h,M.l,M.u,depart,o);
                end
                R.tempsSolveur=R.tempsSolveur+toc(debutAppel);
                temps=toc(R.debut);
                if R.tracer
                    nodes=NaN; gap=NaN;
                    if isfield(info,'numnodes'), nodes=info.numnodes; end
                    if isfield(info,'absolutegap'), gap=info.absolutegap; end
                    R.trace(end+1,:)={R.appels,tag,nvar,nvar-R.n,size(M.A,1),size(M.E,1),...
                        toc(debutAppel),temps,flag,nodes,gap,R.bas,R.haut};
                end
                if temps>R.limite
                    error('calibre:temps','Retour apres la limite (exitflag %d)',flag);
                end
                if flag==0 || flag==2
                    if temps>=R.limite-0.05 || contains(lower(info.message),'maxtime')
                        error('calibre:temps','Limite du solveur');
                    end
                    error('calibre:arret','Arret premature, exitflag %d: %s',flag,info.message);
                end
                if flag==-2
                    R.termines=R.termines+1;
                    if ~isempty(depart) && essai==1
                        R.reprises=R.reprises+1; continue
                    end
                    if ~videOK, error('calibre:vide','Sous-probleme obligatoire infaisable (%s)',tag); end
                    x0=[]; return
                end
                if flag~=1 || isempty(z) || any(~isfinite(z))
                    error('calibre:solveur','exitflag %d: %s',flag,info.message);
                end
                if ~relax
                    iz=round(z);
                    bon=all(abs(z-iz)<=1e-5) && all(M.A*iz<=M.b) && ...
                        all(M.E*iz==M.h) && all(iz>=M.l) && all(iz<=M.u);
                    if ~isempty(depart) && f'*depart<f'*iz, bon=false; end
                    if ~bon && essai==1
                        R.reprises=R.reprises+1; continue
                    end
                    assert(bon,'Solution non entiere ou non admissible');
                    z=iz;
                end
                R.termines=R.termines+1; x0=z(1:R.n); return
            end
        end
    end
end

function bs=majorant(P)
% Majorant entier commun. Pour tout lambda>=0, d'x <= lambda'b +
% sum max(d-A'lambda,0).*u. Multiplicateurs rationnels calcules en entiers.
bs=max(P.d,0)'*P.u;
if isempty(P.A) || any(P.A(:)<0) || any(P.b<0), return; end
a=sum(P.A,1)'; b=sum(P.b);
if max(a)>1e6 || b>1e8 || max(abs(P.d))>1e5 || sum(P.u)>1e4, return; end
j=find(P.d>0 & a>0);
if isempty(j), return; end
q=a(j)'; w=P.d(j)';
% Tous les numerateurs sont entiers exactement representables.
v=b*w+P.u'*max(P.d*q-a*w,0);
bs=min(bs,min(floor(v./q)));
end
