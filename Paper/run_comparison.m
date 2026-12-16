function comparison = run_comparison()
% Recompute the eight Table 2 paths, with one warm-up and three timed runs.
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'results','Comparison',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out));
mkdir(out);
fprintf('Writing comparison results to %s\n',out);
originalPath = path;
pathCleanup = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(fullfile(root,'Table1'),fullfile(root,'Table1','Common'),fullfile(root,'Comparison'),'-begin');
oldThreads = maxNumCompThreads(1);
threadCleanup = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>
comparison = table;
names = ["regular","st1","st3","st4"];
methods = ["ff","opt"];
typeIDs = [0 1 3 4];
timings = zeros(4,2,3);
for rep=0:3
    for k = 1:4
        for m = 1:2
            j = 1+mod(m+k+rep,2);
            method = methods(j);
            if k==1
                r = compare_case("regular",method,"ch4","scaled");
                seconds = sum(r.tsec);
            else
                r = compare_st(typeIDs(k),method);
                seconds = r.time;
            end
            fprintf('run %d, %s %s: %.6f s, %d iterations, control %.5g deg, strain %.6g%%, terminal %.5g deg\n',rep,names(k),method,seconds,sum(r.iters),max(r.ctrlErr(1:end-1)),max(r.epsS),r.etaFlat)
            if rep==3
                save(fullfile(out,names(k)+"_"+method+".mat"),'r');
            end
            if rep>0
                timings(k,j,rep)=seconds;
            end
        end
    end
end
for k=1:4
    for j=1:2
        t = reshape(timings(k,j,:),1,3);
        assert(all(isfinite(t) & t>0));
        load(fullfile(out,names(k)+"_"+methods(j)+".mat"),'r');
        row = table(names(k),methods(j),max(r.ctrlErr(1:end-1)),max(r.epsS),sum(r.iters), ...
            t(1),t(2),t(3),median(t),'VariableNames',{'example','corrector','controlErrorDeg', ...
            'maxStrainPercent','iterations','run1_s','run2_s','run3_s','median_s'});
        comparison = [comparison;row]; %#ok<AGROW>
    end
end
writetable(comparison,fullfile(out,'comparison.csv'));
end
