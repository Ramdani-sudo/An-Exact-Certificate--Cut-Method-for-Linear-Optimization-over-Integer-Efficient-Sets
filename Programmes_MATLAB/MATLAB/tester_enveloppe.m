function T=tester_enveloppe(repetitions)
% Tests independants sur de petits ensembles entiers, avec et sans egalites.
% Aucune lecture de la solution du cas d'Alger.
if nargin<1, repetitions=100; end
old=rng; reset=onCleanup(@()rng(old)); rng(734109,'twister');
calibre.initialiser(); rows=cell(repetitions,9);
for j=1:repetitions
    n=4+mod(j,2);
    P=struct('A',randi([-2 4],3,n),'b',randi([1 8],3,1),'E',[],'h',[],...
        'u',2*ones(n,1),'C',randi([-4 5],2,n),'d',randi([-9 8],n,1));
    if mod(j,4)==0, P.E=[1 -1 zeros(1,n-2)]; P.h=0; end
    if mod(j,7)==0, P.C(:,2)=P.C(:,1); end
    if mod(j,11)==0, P.d=-abs(P.d); end
    if mod(j,13)==0, P.C(2,:)=0; end
    if mod(j,19)==0, P.C(2,:)=-P.C(1,:); end
    if j==1, P.C(:)=0; P.d=ones(n,1); end
    if j==2, P.C(:,end)=0; P.d(end)=30; P.u(1)=0; end
    if j==3, P.C(1,:)=P.C(1,:)*3000000; end  % repli d'echelle
    if j==4, P.b(:)=0; P.A=ones(1,n); P.b=0; end
    P=calibre.normaliser(P);
    X=dec2base(0:3^n-1,3,n)'-'0';
    X=X(:,all(X<=P.u,1)&all(P.A*X<=P.b,1)&all(P.E*X==P.h,1));
    Z=P.C*X; eff=true(1,size(X,2));
    for r=1:numel(eff)
        eff(r)=~any(all(Z>=Z(:,r),1)&any(Z>Z(:,r),1));
    end
    opt=max(P.d'*X(:,eff));
    R=calibre.Calcul(P,15);
    [A,b]=calibre.enveloppe(R);
    assert(all(all(A*X(:,eff)<=b)),'Coupe invalide au test %d',j);
    t=calibre.methode(P,'ECCM',15);
    ok=strcmp(t.status,'OPTIMAL') && t.value==opt && t.ub==opt && ...
        ismember(t.x',X(:,eff)','rows') && t.solved==t.calls;
    rows(j,:)={j,size(X,2),nnz(eff),size(A,1),opt,t.value,t.ub,t.calls,ok};
    if ~ok, error('Echec %d, %s %s (optimum %g, valeur %g).',j,t.status,t.note,opt,t.value); end
end
T=cell2table(rows,'VariableNames',{'test','faisables','efficaces','coupes','optimum','ECCM','borne','appels','valide'});
fprintf('Validation exhaustive : %d tests, %d points faisables, %d efficaces, %d coupes obliques.\n',height(T),sum(T.faisables),sum(T.efficaces),nnz(T.coupes==3));
end
