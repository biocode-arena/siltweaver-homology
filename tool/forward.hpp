#pragma once
#include "columns.hpp"

struct PathSum {
    static constexpr double inverse_temp=.48;
    std::vector<double> odds;
    explicit PathSum(const ColumnBook &b):odds(b.states*b.states) {
        for(int i=0;i<b.states;++i) for(int j=0;j<b.states;++j)
            odds[i*b.states+j]=std::exp(inverse_temp*b.scores[i][j]/ColumnBook::precision);
    }
    double score(const StateSeq &q,const StateSeq &t) const {
        int n=t.size();
        if(n==0 || q.empty()) return 0;
        thread_local std::vector<double> work;
        work.assign(4*n,0);
        double *total=work.data(),*match=total+n,*del=match+n,*long_del=del+n;
        static const double op=std::exp(-inverse_temp*11.5),ex=std::exp(-inverse_temp*.92);
        static const double op2=std::exp(-inverse_temp*21.),ex2=std::exp(-inverse_temp*.14);
        double z=0,start=1,logscale=0;
        for(auto a:q) {
            double diag=0,left=0,insert=0,long_insert=0;
            const double *row=odds.data()+ColumnBook::states*a;
            for(int j=0;j<n;++j) {
                double m=row[t[j]]*(start+diag);
                del[j]=op*match[j]+ex*del[j];long_del[j]=op2*match[j]+ex2*long_del[j];
                insert=op*left+ex*insert;long_insert=op2*left+ex2*long_insert;
                diag=total[j];total[j]=m+del[j]+long_del[j]+insert+long_insert;
                match[j]=left=m;z+=m;
            }
            if(z>1.e180) {
                for(double &x:work) x*=1.e-150;
                z*=1.e-150;start*=1.e-150;logscale+=345.38776394910684;
            }
        }
        return (std::log(std::max(z,1.e-200))+logscale)/inverse_temp;
    }
};
