function D=plan(base,nr,limite,pilote)
% Tables 1-3 du manuscrit. Le pilote et l'etude ont des flux distincts.
noms=["ECCM","Jorge","Boland","O2ES"];
nm=[25 10;30 15;40 20;50 30;60 40;70 50;80 60;90 70;105 80;120 90;135 105;150 120];
groupes=[repmat(nm,3,1) repelem([3;5;8],12)];
G=size(groupes,1); assert(G==36 && ismember(nr,[1 10]));
seed=2026121501+100000*pilote;
stream=RandStream('mrg32k3a','Seed',seed);
ordre=RandStream('mrg32k3a','Seed',seed+1);
% Chaque repetition couvre les 36 configurations. Dans chaque bloc de quatre
% repetitions, chaque methode occupe chaque position exactement une fois.
N=nr*G; P=cell(N,1); rep=reshape(repelem(1:nr,G),[],1);
grp=zeros(N,1); sub=grp; rej=grp; dens=grp; colonnes=grp;
stats=zeros(N,8); id=strings(N,1); h=id; perm=zeros(N,4);
for r=1:nr
    bloc=(r-1)*G+(1:G); grp(bloc)=randperm(ordre,G);
    if mod(r-1,4)==0
        baseOrdre=zeros(G,4); cycles=baseOrdre;
        for j=1:G
            baseOrdre(j,:)=randperm(ordre,4);
            cycles(j,:)=randperm(ordre,4)-1;
        end
    end
    for i=bloc
        j=grp(i); n=groupes(j,1); m=groupes(j,2); p=groupes(j,3);
        perm(i,:)=circshift(baseOrdre(j,:),cycles(j,1+mod(r-1,4)),2);
        sub(i)=100*(j-1)+r;
        stream.Substream=sub(i);
        [P{i},stats(i,:)]=calibre.generer(stream,n,m,p);
        rej(i)=sum(stats(i,6:8));
        if mod(i,36)==0, fprintf('Generation et comptage exact   %d/%d\n',i,N); end
        a=P{i}.A; dens(i)=nnz(a)/(n*m); colonnes(i)=min(sum(a>0,1));
        id(i)=sprintf('n%03d_m%03d_p%d_r%02d',n,m,p,r);
        h(i)=calibre.signature(P{i});
    end
end
assert(all(colonnes>0) && numel(unique(h))==N && numel(unique(sub))==N);
assert(isequal(sort(perm,2),repmat(1:4,N,1)));
for j=1:G
    pos=perm(grp==j,:); assert(size(pos,1)==nr);
    for k=1:4
        assert(all(abs(sum(pos==k,1)-nr/4)<1));
    end
end
ix=repelem((1:N)',4); index=reshape(perm',[],1);
d=groupes(grp(ix),:); method=reshape(noms(index),[],1);
T=table((1:4*N)',id(ix),d(:,1),d(:,2),d(:,3),rep(ix),method,h(ix),grp(ix),sub(ix),rej(ix),dens(ix),colonnes(ix),...
    'VariableNames',{'order','id','n','m','p','replicate','method','problem_sha256','group','sub','rejets','densite','minimum'});
T=[T array2table(stats(ix,:),'VariableNames',{'K','capacite','maximum','cardinal','conflit','rejetMasque','rejetVolume','rejetIdeal'})];
[hash,b]=calibre.empreinte(fullfile(base,'alger_modele.json'));
assert(strcmp(hash,'728203263d12a054057a9b469bc6e819256945c1f673b5ecdd49f7ba2f31b4d1'));
doc=jsondecode(native2unicode(b','UTF-8'));
D=struct('T',T,'P',{P},'index',ix,'names',noms,'groups',groupes,'nr',nr,'limite',limite,...
    'pilote',pilote,'seed',seed,'alger',calibre.normaliser(doc.problem),'algerHash',doc.sha256);
D.alger.casAlger=true;
end
