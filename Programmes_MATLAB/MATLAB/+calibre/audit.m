function out=audit(P,out,delais)
% Hors chronometre, rechercher un dominateur strict dans le modele initial.
if nargin<3, delais=[10 300]; end
if isempty(out.x)
    out.audit='SANS_SOLUTION'; return
end
P=calibre.normaliser(P);
if ~calibre.valide(P,out.x) || out.value~=P.d'*out.x
    out.audit='INVALIDE'; return
end
z=P.C*out.x;
for k=1:numel(delais)
    T=calibre.Calcul(P,delais(k));
    W=T.modele();
    W.A=[W.A;-P.C;-sum(P.C,1)]; W.b=[W.b;-z;-sum(z)-1];
    try
        y=T.resoudre(W,zeros(T.n,1),'verification',true);
        if isempty(y), out.audit='EFFICACE'; else, out.audit='DOMINEE'; end
    catch err
        if ~strcmp(err.identifier,'calibre:temps')
            out.audit='ERREUR'; out.note=[out.note ' Audit ' err.message];
        end
    end
    out.auditSeconds=out.auditSeconds+toc(T.debut); out.auditCalls=out.auditCalls+T.appels;
    if ~strcmp(out.audit,'A_VERIFIER'), break; end
end
end
