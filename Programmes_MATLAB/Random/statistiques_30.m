function [W,F,G]=statistiques_30(nom)
% Tests par triplet, aucun empilement des valeurs p=3,5,8.
% MATLAB sans Statistics Toolbox. Les deux indicateurs sont a minimiser.
if nargin==0,nom='mesures30';end
rep=fullfile(fileparts(mfilename('fullpath')),nom);
A=load(fullfile(rep,'tout.mat'),'T'); T=A.T;
assert(height(T)==5400 && numel(unique(string(T.sha256)))==1080);
assert(all(T.proof==1),'En cas de censure revoir la population des tests.');
names=["ECCM" "Jorge" "Boland" "O2ES" "ablation"];
metrics=["temps_s" "sous_problemes"];
groups=unique([T.n T.m T.p],'rows'); assert(size(groups,1)==36);
B=19999; stream=RandStream('mt19937ar','Seed',2026121552);
perms4=perms(1:4); rows=cell(288,16); omni=cell(72,10); summary=cell(180,14);
a=0; f=0; r=0;
for g=1:36
    z=groups(g,:);mask=all([T.n T.m T.p]==z,2);
    X=zeros(30,5,2);
    for m=1:5
        k=find(mask & string(T.method)==names(m));
        [replic,ix]=sort(T.replication(k)); k=k(ix);
        assert(isequal(replic,(1:30)'));
        if m==1, inst=string(T.sha256(k));else,assert(all(inst==string(T.sha256(k))));end
        X(:,m,1)=T.capped_s(k); X(:,m,2)=T.completed(k);
        r=r+1;
        summary(r,:)=[num2cell(z),{char(names(m))},num2cell([numel(k) sum(T.proof(k)) ...
            mean(X(:,m,1)) median(X(:,m,1)) mean(X(:,m,2)) median(X(:,m,2)) sum(X(:,m,2)) ...
            mean(T.value(k)) min(T.value(k)) max(T.value(k))])];
    end
    for metric=1:2
        v=X(:,:,metric);
        % Resolution native de tic/toc (1e-7 s) pour les ex aequo.
        if metric==1, v=round(v*1e7)/1e7; end
        ranks=zeros(30,4);
        for i=1:30,ranks(i,:)=milieux(v(i,1:4)')';end
        A2=round(2*(ranks-2.5)); obs=sum(sum(A2,1).^2);
        denom=sum(A2(:).^2); q=0; prob=1;
        if denom>0
            q=3*obs/denom; % Friedman corrige des ex aequo
            accum=zeros(B,4);
            for i=1:30
                rnd=randi(stream,24,B,1);
                temp=A2(i,:);
                accum=accum+reshape(temp(perms4(rnd,:)),B,4);
            end
            prob=(1+nnz(sum(accum.^2,2)>=obs))/(B+1);
        end
        f=f+1;
        omni(f,:)=[num2cell(z),{char(metrics(metric)),30,q,q/(30*3),prob,NaN,B}];
        for b=2:5
            if metric==1
                d=round(v(:,1)*1e7)-round(v(:,b)*1e7); unit=1e7;
            else
                d=v(:,1)-v(:,b);unit=1;
            end
            [wp,wm,p,rb]=signe_rang(d);
            a=a+1; rows(a,:)=[num2cell(z),{char(metrics(metric)),char(names(b))},...
                num2cell([30,nnz(d<0),nnz(d==0),nnz(d>0),median(d)/unit,wp,wm,rb,p,NaN,NaN])];
        end
    end
end
W=cell2table(rows,'VariableNames',{'n','m','p','indicateur','comparateur','paires','ECCM_mieux','egalites','ECCM_moins_bien','mediane_diff','Wplus','Wmoins','r_biserial','p_exact','p_Holm','significatif'});
F=cell2table(omni,'VariableNames',{'n','m','p','indicateur','paires','Q_Friedman','W_Kendall','p_permutation','p_Holm','permutations'});
G=cell2table(summary,'VariableNames',{'n','m','p','methode','instances','preuves','temps_moyen','temps_median','nb_moyen','nb_median','nb_total','preference_moyenne','preference_min','preference_max'});
ablation=strcmp(W.comparateur,'ablation');
W.p_Holm(~ablation)=holm(W.p_exact(~ablation)); % 216 comparaisons
W.p_Holm(ablation)=holm(W.p_exact(ablation)); % 72 controles
W.significatif=double(W.p_Holm<=.05);
F.p_Holm=holm(F.p_permutation); % 72 tests globaux distincts
writetable(W(~ablation,:),fullfile(rep,'Wilcoxon_Holm.csv'));
writetable(W(ablation,:),fullfile(rep,'ablation_Holm.csv'));
writetable(F,fullfile(rep,'Friedman.csv'));
writetable(G,fullfile(rep,'configurations.csv'));
save(fullfile(rep,'statistiques.mat'),'W','F','G');
disp('Wilcoxon apparie exact, Holm, Friedman par permutation et W de Kendall termines.');
end
function y=milieux(x)
[v,ix]=sort(x);y=zeros(size(x)); n=numel(x); i=1;
while i<=n
    j=i;
    while j<n && v(j+1)==v(i),j=j+1;end
    y(ix(i:j))=(i+j)/2;i=j+1;
end
end
function [wp,wm,p,r]=signe_rang(x)
x=x(x~=0); k=numel(x);
if k==0,wp=0;wm=0;p=1;r=0;return;end
t=round(2*milieux(abs(x)));
wp=sum(t(x>0))/2;wm=sum(t(x<0))/2; r=(wp-wm)/(wp+wm);
% Comptage exact des 2^k changements de signes, y compris rangs moyens.
count=zeros(1,sum(t)+1);count(1)=1; total=0;
for a=t'
    idx=1:total+1;
    count(idx+a)=count(idx+a)+count(idx);
    total=total+a;
end
assert(sum(count)==2^k);
p=min(1,2*sum(count(1:1+2*min(wp,wm)))/2^k);
end
function out=holm(p)
[v,idx]=sort(p);N=numel(v);out=zeros(N,1);
out(idx)=min(1,cummax(v.*(N:-1:1)'));
end
