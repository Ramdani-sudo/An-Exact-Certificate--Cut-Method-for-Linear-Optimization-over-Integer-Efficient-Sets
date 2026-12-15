function T=table30(D,S,order)
N=numel(S); c=cell(5*N,31);
for i=1:N
    k=4*i-3; a=D.T(k,:);
    for j=1:5
        r=S{i}{j};
        cap=300;ok=strcmp(r.status,'OPTIMAL');
        if ok,cap=r.seconds;end
        c(5*i-5+j,:)=[{i,char(a.id),char(a.problem_sha256),a.n,a.m,a.p,a.replicate,...
            j,char(order(i,j)),r.status,double(ok),r.seconds,cap,r.calls,r.solved,r.solverSeconds,...
            r.iterations,r.value,r.ub,r.ub-r.value},num2cell(r.renfort.stats),num2cell(r.renfort.work),{mat2str(r.x')}];
    end
end
T=cell2table(c,'VariableNames',{'block','instance','sha256','n','m','p','replication','position','method',...
 'status','proof','elapsed_s','capped_s','calls','completed','search_s','iterations','value','upper_bound','gap',...
 'proposals','witnesses','used_for_sum','corners','sum_lower','prefixes','extensions','tested','rejected','by_sum','decision'});
end
