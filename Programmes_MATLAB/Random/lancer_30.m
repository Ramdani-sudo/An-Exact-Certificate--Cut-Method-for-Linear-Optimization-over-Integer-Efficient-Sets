function T=lancer_30(nproc,nom)
% Calcul chronometre des quatre methodes et de l'ablation. Aucun optimum
% de reference n'est lu. Reprise sur les blocs complets de la meme version.
if nargin<1,nproc=2;end
if nargin<2,nom='mesures30';end
assert(ismember(nproc,[1 2]));
base=fileparts(mfilename('fullpath'));
assert(strcmpi(which('calibre.eccm'),fullfile(base,'+calibre','eccm.m')));
D=calibre.charger30(base); N=numel(D.P);
dir0=fullfile(base,nom); if ~isfolder(dir0),mkdir(dir0);end
files=dir(fullfile(base,'+calibre','*.m'));
digest=cellfun(@(s)calibre.empreinte(fullfile(base,'+calibre',s)),{files.name},'UniformOutput',false);
meta=struct('version',version,'nproc',nproc,'code',{digest},'run',calibre.empreinte([mfilename('fullpath') '.m']),...
    'plan',calibre.empreinte(fullfile(base,'plan30','instances.mat')),'budget',300);
stream=RandStream('mt19937ar','Seed',2026121551);
sel=1:4:4*N; pos=zeros(N,1);
for g=1:36
    ix=find(D.T.group(sel)==g); pos(ix)=mod(randperm(stream,30)-1,5)+1;
end
order=reshape(D.T.method,4,[])';
order(:,5)="";
% Les positions relatives des 4 methodes restent celles du plan original.
for j=1:N
    v=order(j,1:4); k=pos(j);
    order(j,:)=[v(1:k-1) "ablation" v(k:end)]; %#ok<AGROW>
end
id=fullfile(dir0,'version.mat');
if isfile(id)
    q=load(id);assert(isequal(meta,q.meta)&&isequal(order,q.order),'Code ou plan modifie. Employer un autre dossier.');
else
    save(id,'meta','order');
end
if nproc==2
    pool=gcp('nocreate'); if isempty(pool),pool=parpool('local',2);end
    assert(pool.NumWorkers==2);
    f=parfevalOnAll(pool,@echauffement,0,base); wait(f);fetchOutputs(f);
else
    echauffement(base)
end
S=cell(N,1); timer=tic;
for a=1:18:N
    block=a:min(N,a+17); path=fullfile(dir0,sprintf('bloc_%04d.mat',a));
    if isfile(path)
        saved=load(path); B=saved.B;
    else
        prob=D.P(block); jobs=order(block,:); B=cell(size(block));
        if nproc==2
            parfor j=1:numel(block)
                B{j}=evaluer(prob{j},jobs(j,:));
            end
        else
            for j=1:numel(block), B{j}=evaluer(prob{j},jobs(j,:)); end
        end
        save(path,'B','block');
    end
    S(block)=B;
    fprintf('%d/%d instances, %d mesures principales, %d ablations, %.2f s\n',block(end),N,block(end)*4,block(end),toc(timer));
    if isfile(fullfile(dir0,'PAUSE.txt')),T=[];return;end
end
T=calibre.table30(D,S,order);
writetable(T,fullfile(dir0,'resultats.csv'));
save(fullfile(dir0,'tout.mat'),'S','meta','T','order');
fprintf('Mesures terminees. %d lignes.\n',height(T));
end

function echauffement(base)
addpath(base,'-begin');
assert(strcmpi(which('calibre.chercher'),fullfile(base,'+calibre','chercher.m')));
calibre.initialiser();
local=RandStream('mrg32k3a','Seed',923300);
for p=[3 5 8]
    P=calibre.generer(local,30,15,p);
    evaluer(P,["ECCM" "Jorge" "Boland" "O2ES" "ablation"]);
end
end
function B=evaluer(P,noms)
B=cell(1,5);
for k=1:5
    nom=noms(k); avec=nom~="ablation"; if ~avec,nom="ECCM";end
    r=calibre.methode(P,nom,300,avec,true);
    assert(~strcmp(r.status,'ERROR'),'Erreur %s %s',nom,r.note);
    if ~isempty(r.x),assert(calibre.valide(P,r.x) && P.d'*r.x==r.value && r.value<=r.ub);end
    B{k}=r;
end
end
