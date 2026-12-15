function T=lancer_robustesse(nproc,nom,pilote)
% Verification externe sur 6 triplets, contraintes locales binaires.
% Les quatre methodes utilisent ici intlinprog. Budget de 300 s par run.
if nargin<1,nproc=2;end
if nargin<2,nom='robustesse';end
if nargin<3,pilote=false;end
assert(ismember(nproc,[1 2]));
base=fileparts(mfilename('fullpath'));rep=fullfile(base,nom);
assert(strcmpi(which('calibre.eccm'),fullfile(base,'+calibre','eccm.m')));
if ~isfolder(rep),mkdir(rep);end
budget=300;
files=dir(fullfile(base,'+calibre','*.m'));
digest=cellfun(@(s)calibre.empreinte(fullfile(base,'+calibre',s)),{files.name},'UniformOutput',false);
meta=struct('version',version,'nproc',nproc,'code',{digest},'run',calibre.empreinte([mfilename('fullpath') '.m']),...
    'plan',calibre.empreinte(fullfile(base,'plan_robuste.m')),'budget',budget,'pilote',pilote);
f=fullfile(rep,'instances.mat');
if isfile(f)
    saved=load(f);
    assert(isequal(meta,saved.meta),'Version modifiee. Utiliser un nouveau dossier.');
    D=saved.D;
else
    D=plan_robuste(pilote);
    save(f,'D','meta','-v7');
    writetable(D.T,fullfile(rep,'plan.csv'));
end
N=height(D.T); assert(N==6*(1+29*double(~pilote)));
for k=1:N,assert(strcmp(D.T.sha256{k},calibre.signature(D.P{k})));end
fprintf('Plan fixe, %d modeles binaires, SHA-256 %s\n',N,calibre.empreinte(f));
if nproc==2
    pool=gcp('nocreate'); if isempty(pool),pool=parpool('local',2);end
    assert(pool.NumWorkers==2);
    z=parfevalOnAll(pool,@chauffer,0,base);wait(z);fetchOutputs(z);
else
    chauffer(base);
end
allruns=cell(N,1); chrono=tic;
for a=1:6:N
    J=a:min(a+5,N);part=fullfile(rep,sprintf('bloc_%04d.mat',a));
    if isfile(part)
        saved=load(part);B=saved.B;
    else
        B=cell(numel(J),1); P=D.P(J); O=D.jobs(J,:);
        if nproc==2
            parfor k=1:numel(J)
                B{k}=run_one(P{k},O(k,:),budget);
            end
        else
            for k=1:numel(J), B{k}=run_one(P{k},O(k,:),budget);end
        end
        save(part,'B','J');
    end
    allruns(J)=B;
    fprintf('Robustesse %d/%d, %d calculs, %.1f s\n',J(end),N,J(end)*4,toc(chrono));
    if isfile(fullfile(rep,'PAUSE.txt')),T=[];return;end
end
out=cell(4*N,20);
for i=1:N
    for j=1:4
        r=allruns{i}{j};z=D.T(i,:);
        out(4*i-4+j,:)={z.instance{1},z.sha256{1},z.n,z.m,z.p,z.replication,j,r.method,r.status,...
            double(strcmp(r.status,'OPTIMAL')),r.seconds,r.calls,r.solved,r.value,r.ub,r.ub-r.value,...
            mat2str(r.x'),r.iterations,r.retries,r.note};
    end
end
T=cell2table(out,'VariableNames',{'instance','sha256','n','m','p','replication','position','method','status',...
    'proof','elapsed_s','calls','completed','value','upper_bound','gap','decision','iterations','retries','note'});
writetable(T,fullfile(rep,'resultats.csv'));
save(fullfile(rep,'tout.mat'),'T','allruns','meta');
fprintf('Robustesse terminee. %d observations, %d preuves.\n',height(T),sum(T.proof));
end
function B=run_one(P,order,budget)
B=cell(1,4);
for i=1:4
    r=calibre.methode(P,order(i),budget);
    assert(~strcmp(r.status,'ERROR'),'%s : %s',r.method,r.note);
    if ~isempty(r.x),assert(calibre.valide(P,r.x) && r.value==P.d'*r.x && r.ub>=r.value);end
    B{i}=r;
end
end
function chauffer(base)
addpath(base,'-begin');
calibre.initialiser();
P=struct('A',[1 2 0;0 1 2],'b',[2;2],'C',[3 1 0;0 3 2;2 0 3],'d',[1;4;2],...
    'u',ones(3,1),'E',[],'h',[]);
run_one(calibre.normaliser(P),["ECCM" "Jorge" "Boland" "O2ES"],30);
end
