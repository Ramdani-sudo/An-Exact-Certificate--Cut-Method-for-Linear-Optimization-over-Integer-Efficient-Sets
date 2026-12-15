function portfolio_ECCM(destination)
% Two separate experiments. Within a budget, all four algorithms start from
% scratch in the fixed order of the archived design. Reference used after timing.
if nargin<1, destination=fullfile(pwd,'portfolio_results'); end
if ~isfolder(destination), mkdir(destination); end
base=fileparts(mfilename('fullpath')); addpath(base);
D=calibre.charger(base,300); P=D.alger;
assert(isequal(string(D.names(:))',["ECCM","Jorge","Boland","O2ES"]));
assert(P.casAlger && numel(P.u)==38);
calibre.initialiser();
metadata=struct('version',version,'machine',computer,'date',char(datetime('now')),'sha256',D.algerHash);
for budget=[15,300]
    f=fullfile(destination,sprintf('Alger_%d.json',budget));
    assert(~isfile(f),'Choose a new destination to preserve existing measurements.');
    R=cell(4,1);
    for k=1:4
        r=calibre.methode(P,D.names(k),budget);
        fprintf('%ds %s %s %.7fs %d/%d value=%g UB=%g\n',budget,r.method,r.status,r.seconds,r.solved,r.calls,r.value/100,r.ub/100);
        if strcmp(r.status,'ERROR'), error('%s',r.note); end
        if ~isempty(r.x), r.image=P.C*r.x; else, r.image=[]; end
        R{k}=r;
        save(fullfile(destination,sprintf('raw_%d.mat',budget)),'R','metadata');
    end
    for k=1:4
        r=calibre.audit(P,R{k},[30 300]);
        assert(strcmp(r.audit,'EFFICACE'),'No efficiency certificate for %s, inspect the raw file.',r.method);
        R{k}=r;
    end
    rec=struct('metadata',metadata,'runs',{R});
    fid=fopen(f,'w'); assert(fid~=-1); fprintf(fid,'%s\n',jsonencode(rec)); fclose(fid);
    fprintf('Audit OK %s\n',f);
end
end
