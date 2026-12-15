function [T,R]=lancer_portefeuille(mode,destination)
% MATLAB R2022b + Optimization Toolbox. Placer le dossier courant ici.
% lancer_portefeuille                 ECCM seul avec limite de 15 secondes
% lancer_portefeuille('comparatif')   4 methodes, deux budgets, essais en serie
% lancer_portefeuille('equilibre')    4 ordres equilibres, 15 et 300 secondes
% Les appels sont independants. Aucune lecture des resultats de reference.
if nargin<1, mode='eccm'; end
if nargin<2, destination=fullfile(pwd,['resultats_' datestr(now,'yyyymmdd_HHMMSS')]); end
mode=validatestring(mode,{'eccm','comparatif','equilibre'});
P=modele_portefeuille();
if exist(destination,'dir'), error('Choisir un nouveau dossier pour conserver les mesures precedentes.'); end
mkdir(destination);
noms=["ECCM" "Jorge" "Boland" "O2ES"];
ordre=[1 2 4 3;2 3 1 4;3 4 2 1;4 1 3 2];
budgets=[15 300];
if strcmp(mode,'eccm'), ordre=1; budgets=15;
elseif strcmp(mode,'comparatif'), ordre=1:4;
end
% Les sequences equilibrees permutent chaque position et chaque predecesseur.
calibre.initialiser();
meta=struct('matlab',version,'ordre',ordre,'methodes',noms,'mode',mode,...
    'debut',datestr(now,31),'empreinte',calibre.empreinte(fullfile(fileparts(mfilename('fullpath')),'alger_modele.json')));
n=numel(ordre)*numel(budgets); R=cell(n,1); donnees=cell(n,17); i=0;
champs={'limite_s','serie','position','methode','statut','temps_s','appels','resolus','iterations',...
    'dividendes_DA','borne_DA','ecart_DA','richesse_DA','charge','solveur_s','septembre','decembre'};
for b=budgets
    for j=1:size(ordre,1)
        for k=1:size(ordre,2)
            i=i+1; nom=noms(ordre(j,k));
            r=calibre.methode(P,nom,b);
            R{i}=r;
            if strcmp(r.status,'ERROR')
                save(fullfile(destination,'anomalie.mat'),'meta','R');
                error('%s en erreur : %s',nom,r.note);
            end
            w=NaN; l=NaN; sept=''; dec='';
            if ~isempty(r.x)
                assert(calibre.valide(P,r.x) && P.d'*r.x==r.value && r.ub>=r.value);
                z=P.C*r.x; w=z(1); l=-z(2);
                sept=mat2str(r.x(1:6)'); dec=mat2str(r.x(7:12)');
            end
            donnees(i,:)={b,j,k,char(nom),r.status,r.seconds,r.calls,r.solved,r.iterations,...
                r.value/100,r.ub/100,(r.ub-r.value)/100,w,l,r.solverSeconds,sept,dec};
            fprintf('%d/%d %d s %s %s  %.4f s   %d/%d   %.2f DA   UB %.2f\n',i,n,b,nom,r.status,r.seconds,r.solved,r.calls,r.value/100,r.ub/100);
            save(fullfile(destination,'mesures.mat'),'meta','R');
            T=cell2table(donnees(1:i,:),'VariableNames',champs);
            writetable(T,fullfile(destination,'mesures.csv'));
        end
    end
end
for i=1:n
    R{i}=calibre.audit(P,R{i},[15 120]);
    if ~isempty(R{i}.x), assert(strcmp(R{i}.audit,'EFFICACE'),'Verifier le certificat %d.',i); end
end
T.audit=cellfun(@(r)string(r.audit),R);
cert=strcmp(T.statut,'OPTIMAL');
if any(cert)
    v=T.dividendes_DA(find(cert,1));
    assert(all(T.dividendes_DA(cert)==v) && all(T.ecart_DA(cert)==0));
    assert(all(T.borne_DA>=v) && all(T.dividendes_DA<=v|isnan(T.dividendes_DA)));
end
save(fullfile(destination,'mesures.mat'),'meta','R','T');
writetable(T,fullfile(destination,'mesures.csv'));
fid=fopen(fullfile(destination,'mesures.json'),'w');
assert(fid>=0); fprintf(fid,'%s\n',jsonencode(struct('meta',meta,'resultats',{R}))); fclose(fid);
fprintf('Fichiers enregistres dans %s\n',destination);
end
