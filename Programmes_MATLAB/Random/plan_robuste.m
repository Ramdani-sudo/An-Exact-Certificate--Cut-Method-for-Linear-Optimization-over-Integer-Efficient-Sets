function D=plan_robuste(pilote)
% Six configurations binaires. Aucun budget commun, aucun choix fonde sur
% la preference ou les temps. Flux independant de la famille principale.
if nargin==0,pilote=false;end
nr=30; if pilote,nr=1;end
seed=2026121591+100*pilote;
rs=RandStream('mrg32k3a','Seed',seed);
order=RandStream('mrg32k3a','Seed',seed+1);
G=[12 8 3;16 12 3;12 8 5;16 12 5;12 8 8;16 12 8];
names=["ECCM" "Jorge" "Boland" "O2ES"]; N=nr*size(G,1);
probs=cell(N,1);jobs=strings(N,4);raw=cell(N,12);
% Un groupe de quatre repetitions contient chaque position une fois.
for r=1:nr
    gr=randperm(order,6);
    if mod(r-1,4)==0
        perm=zeros(6,4);rot=perm;
        for j=1:6,perm(j,:)=randperm(order,4);rot(j,:)=randperm(order,4)-1;end
    end
    for t=1:6
        j=gr(t); i=6*(r-1)+t; n=G(j,1); m=G(j,2); p=G(j,3);
        sub=100*(j-1)+r;rs.Substream=sub;
        [P,info]=generer(rs,n,m,p);
        assert(calibre.petite_capacite(P)==0);
        probs{i}=P; jobs(i,:)=names(circshift(perm(j,:),rot(j,mod(r-1,4)+1),2));
        key=sprintf('B_n%02d_m%02d_p%d_r%02d',n,m,p,r);
        raw(i,:)=[{key,calibre.signature(P),j,n,m,p,r,sub},num2cell(info)];
    end
end
T=cell2table(raw,'VariableNames',{'instance','sha256','group','n','m','p','replication','substream','feasible','max_units','support_reject','other_reject'});
T=[T array2table(jobs,'VariableNames',{'first','second','third','fourth'})];
assert(numel(unique(T.sha256))==N);
if ~pilote
    for j=1:6
        for met=names,assert(all(ismember(sum(jobs(T.group==j,:)==met),[7,8])));end
    end
end
D=struct('P',{probs},'T',T,'jobs',jobs,'names',names,'seed',seed,'pilot',pilote);
end

function [P,info]=generer(s,n,m,p)
rs=0;rc=0;
persistent bin12 bin16
if isempty(bin12)
    bin12=double(dec2bin(0:2^12-1,12)'-'0');
    bin16=double(dec2bin(0:2^16-1,16)'-'0');
end
if n==12,allX=bin12;else,allX=bin16;end
while true
    A=zeros(m,n);
    for i=1:m
        J=randperm(s,n,4);A(i,J)=randi(s,[1 10],1,4);
    end
    if any(all(A==0,1)),rs=rs+1;continue;end
    b=max(max(A,[],2),ceil(65*sum(A,2)/100));
    C=randi(s,[0 10],p,n);
    X=allX(:,all(A*allX<=b,1)); maxunits=max(sum(X,1));
    Z=C*X;
    if maxunits<7 || sum(max(Z,[],2))==max(sum(Z,1))
        rc=rc+1;continue
    end
    d=randi(s,[-5 10],n,1);
    P=calibre.normaliser(struct('A',A,'b',b,'C',C,'d',d,'u',ones(n,1),'E',[],'h',[]));
    info=[size(X,2),maxunits,rs,rc];return
end
end
