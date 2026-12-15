function V=tester_generalisation(reps)
if nargin<1, reps=40; end
rng0=rng; restore=onCleanup(@()rng(rng0)); rng(712901,'twister');
S=cell(3*reps,10); i=0;
for p=[3 5 8]
 for j=1:reps
    i=i+1; n=4+mod(j,2); K=2+mod(j,3);
    A=[randi([3 5],1,n);randi([0 4],3,n)]; A(1,1)=3;
    b=[3*K+2;randi([2 9],3,1)];
    u=min(floor(b./A),[],1)'; d=randi([-5 10],n,1);
    C=randi([0 6],p,n);
    if mod(j,4)==0,C(:,end)=C(:,1);d(1)=-3;d(end)=7;end
    if mod(j,7)==0, C(1,:)=0; end
    if mod(j,9)==0, d=-abs(d);end
    if j==1, C(:)=0; end
    if j==2, C(:,1)=0; d(1)=12;end
    if j==3, C(3,:)=C(1,:); end
    if j==4, b(2)=0; A(2,1)=0; u=min(floor(b./A),[],1)'; end
    P=calibre.normaliser(struct('A',A,'b',b,'C',C,'d',d,'u',u,'E',[],'h',[]));
    base=K+1; X=dec2base(0:base^n-1,base,n)'-'0'; X=X(:,all(A*X<=b,1));
    Z=C*X; eff=true(1,size(X,2));
    for k=1:numel(eff), eff(k)=~any(all(Z>=Z(:,k),1)&any(Z>Z(:,k),1)); end
    [~,l]=max(sum(Z,1)); [W,h]=calibre.temoins(P,X(:,l),K);
    assert(all(ismember(W',Z','rows')) && all(sum(Z(:,eff),1)>=h));
    E=Z(:,eff); for z=1:size(E,2), assert(~any(all(W>=E(:,z),1)&any(W>E(:,z),1)));end
    opt=max(d'*X(:,eff));
    noms=["ECCM","ECCM","Jorge","Boland","O2ES"];
    for methode=1:numel(noms)
        actif=methode~=2;
        r=calibre.methode(P,noms(methode),15,actif,true);
        if ~strcmp(r.status,'OPTIMAL') || r.value~=opt || r.ub~=opt || r.renfort.K~=K || ...
              ~ismember(r.x',X(:,eff)','rows') || r.solved~=r.calls
            save('echec_validation.mat','P','r','i','actif','opt')
            error('Test %d option %d. %s attendu %.0f valeur %.0f. %s',i,actif,r.status,opt,r.value,r.note);
        end
    end
    S(i,:)={p,j,K,n,size(X,2),nnz(eff),opt,h,size(W,2),true};
 end
end
V=cell2table(S,'VariableNames',{'p','test','K','n','faisables','efficaces','optimum','coupe','temoins','valide'});
fprintf('Succes %d tests des deux options, %d points admissibles, %d efficaces.\n',height(V),sum(V.faisables),sum(V.efficaces))
end
