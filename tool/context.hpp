#pragma once
#include "profile.hpp"

// Eigenvectors of a small, real symmetric matrix (Jacobi rotations).
template<int N> struct Eigen {
    using Mat=std::array<std::array<double,N>,N>;
    Mat vectors{}; std::array<double,N> values{};
    explicit Eigen(Mat a) {
        for(int i=0;i<N;++i) vectors[i][i]=1;
        for(int sweep=0;sweep<80;++sweep) {
            double off=0;
            for(int i=0;i<N;++i) for(int j=i+1;j<N;++j) {
                double e=a[i][j];
                if(std::abs(e)<1.e-11) continue;
                off=std::max(off,std::abs(e));
                double tau=(a[j][j]-a[i][i])/(2*e);
                double t=std::copysign(1.,tau)/(std::abs(tau)+std::sqrt(1+tau*tau));
                double c=1/std::sqrt(1+t*t),s=c*t;
                a[i][i]-=t*e;a[j][j]+=t*e;a[i][j]=a[j][i]=0;
                for(int k=0;k<N;++k) {
                    if(k!=i && k!=j) {
                        double v=a[k][i],w=a[k][j];
                        a[k][i]=a[i][k]=c*v-s*w;a[k][j]=a[j][k]=s*v+c*w;
                    }
                    double v=vectors[k][i],w=vectors[k][j];
                    vectors[k][i]=c*v-s*w;vectors[k][j]=s*v+c*w;
                }
            }
            if(off<1.e-9) break;
        }
        for(int k=0;k<N;++k) values[k]=a[k][k];
        for(int i=0;i<N;++i) {
            int best=i;
            for(int j=i+1;j<N;++j) if(values[j]>values[best]) best=j;
            std::swap(values[i],values[best]);
            for(auto &row:vectors) std::swap(row[i],row[best]);
        }
    }
};

struct ContextModel {
    static constexpr int properties=4,features=5*properties,dims=6;
    using Raw=std::array<float,features>;
    using Latent=std::array<float,dims>;
    using Mat=Eigen<features>::Mat;
    std::array<Raw,dims> axes{};
    Latent intercept{},cross{},square{};
    float constant=0;
    static const auto& residue_properties() {
        static const auto basis=[] {
            Eigen<20>::Mat a{};
            double mean[20]={},all=0;
            for(int i=0;i<20;++i) {
                for(int j=0;j<20;++j) mean[i]+=background[j]*matrix[i][j];
                all+=mean[i]*background[i];
            }
            for(int i=0;i<20;++i) for(int j=0;j<20;++j)
                a[i][j]=std::sqrt(background[i]*background[j])*(matrix[i][j]-mean[i]-mean[j]+all);
            Eigen<20> eig(a);
            std::array<std::array<float,properties>,21> props{};
            for(int i=0;i<20;++i) for(int k=0;k<properties;++k)
                props[i][k]=std::clamp(eig.vectors[i][k]/std::sqrt(background[i]),-3.2,3.2);
            return props;
        }();
        return basis;
    }
    static std::vector<Raw> describe(const Seq &seq) {
        const auto &basis=residue_properties();
        using V=std::array<float,properties>;
        int n=seq.size();
        std::vector<V> buf(n+16);
        V mean{};
        for(int i=0;i<n;++i) {
            buf[8+i]=basis[seq[i]];
            for(int k=0;k<properties;++k) mean[k]+=buf[8+i][k];
        }
        for(auto &x:mean) x/=(n+32);
        std::vector<Raw> out(n);
        for(int i=0;i<n;++i) {
            auto *p=buf.data()+8+i;
            for(int k=0;k<properties;++k) {
                float common=.32f*mean[k];
                out[i][5*k]=.5f*(p[-1][k]+p[1][k])-common;
                out[i][5*k+1]=.5f*(p[-2][k]+p[2][k])-common;
                out[i][5*k+2]=.25f*(p[-3][k]+p[3][k]+p[-4][k]+p[4][k])-common;
                out[i][5*k+3]=.125f*(p[-8][k]+p[8][k]+p[-7][k]+p[7][k]+p[-6][k]+p[6][k]+p[-5][k]+p[5][k])-common;
                out[i][5*k+4]=.166667f*(p[1][k]+p[2][k]+p[3][k]-p[-1][k]-p[-2][k]-p[-3][k]);
            }
        }
        return out;
    }
    struct Samples {
        Mat within{},between{};
        std::array<double,features> sum{};
        double weight=0;
        void add(const Raw &x,const Raw &y,double w) {
            weight+=w;
            for(int i=0;i<features;++i) {
                sum[i]+=w*(x[i]+y[i])*.5;
                for(int j=0;j<=i;++j) {
                    within[i][j]+=w*(x[i]*x[j]+y[i]*y[j])*.5;
                    between[i][j]+=w*(x[i]*y[j]+y[i]*x[j])*.5;
                }
            }
        }
    };
    void fit(const std::vector<Samples> &samples) {
        Samples agg;
        for(auto &s:samples) {
            agg.weight+=s.weight;
            for(int i=0;i<features;++i) {
                agg.sum[i]+=s.sum[i];
                for(int j=0;j<=i;++j) {
                    agg.within[i][j]+=s.within[i][j];agg.between[i][j]+=s.between[i][j];
                }
            }
        }
        if(agg.weight<40) return;
        for(auto &m:agg.sum) m/=agg.weight;
        Mat a{},b{};
        for(int i=0;i<features;++i) for(int j=0;j<=i;++j) {
            a[i][j]=a[j][i]=agg.within[i][j]/agg.weight-agg.sum[i]*agg.sum[j];
            b[i][j]=b[j][i]=agg.between[i][j]/agg.weight-agg.sum[i]*agg.sum[j];
            if(i==j) a[i][j]+=.025;
        }
        Eigen<features> variances(a);
        Mat w{},c{},bw{};
        for(int i=0;i<features;++i) for(int j=0;j<features;++j) for(int k=0;k<features;++k)
            w[i][j]+=variances.vectors[i][k]*variances.vectors[j][k]/std::sqrt(std::max(.02,variances.values[k]));
        for(int i=0;i<features;++i) for(int j=0;j<features;++j) for(int k=0;k<features;++k) bw[i][j]+=b[i][k]*w[k][j];
        for(int i=0;i<features;++i) for(int j=0;j<features;++j) for(int k=0;k<features;++k) c[i][j]+=w[i][k]*bw[k][j];
        Eigen<features> conserved(c);
        for(int k=0;k<dims;++k) {
            float r=std::clamp(conserved.values[k],0.,.78)*std::min(1.,agg.weight/1000.);
            float inv=1.f/(1-r*r);
            cross[k]=r*inv;square[k]=.5f*r*r*inv;constant+=.5f*std::log(inv);
            for(int j=0;j<features;++j) {
                for(int i=0;i<features;++i) axes[k][j]+=w[j][i]*conserved.vectors[i][k];
                intercept[k]-=axes[k][j]*agg.sum[j];
            }
        }
    }
    Latent project(const Raw &x) const {
        Latent z;
        for(int k=0;k<dims;++k) {
            float v=intercept[k];
            #pragma omp simd reduction(+:v)
            for(int j=0;j<features;++j) v+=axes[k][j]*x[j];
            z[k]=std::clamp(v,-2.7f,2.7f);
        }
        return z;
    }
    inline float log_odds(const float *x,const float *y) const {
        float v=constant;
        for(int k=0;k<dims;++k) v+=cross[k]*x[k]*y[k]-square[k]*(x[k]*x[k]+y[k]*y[k]);
        return std::clamp(v,-3.f,2.6f);
    }
};

struct LocalContexts {
    ContextModel model;
    std::vector<ContextModel::Samples> training;
    std::vector<std::vector<ContextModel::Latent>> position;
    LocalContexts(const std::vector<Protein> &nodes,const std::vector<std::vector<Edge>> &links) {
        int count=nodes.size();
        std::vector<std::vector<ContextModel::Raw>> raw(count);
        #pragma omp parallel for schedule(dynamic,16)
        for(int q=0;q<count;++q) raw[q]=ContextModel::describe(nodes[q].seq);
        training.resize(omp_get_max_threads());
        #pragma omp parallel for schedule(dynamic,4)
        for(int q=0;q<count;++q) {
            auto &row=links[q];
            int n=0;while(n<(int)row.size() && row[n].score>=34) ++n;
            if(n==0) continue;
            Profile profile(nodes[q].seq);
            int take=std::min(n,6);
            for(int k=0;k<take;++k) {
                int t=row[k*n/take].id;
                if(t<=q) continue;
                Trace fit=trace_alignment(profile,nodes[q].seq,nodes[t].seq);
                if(fit.matches<24 || fit.identical>.60*fit.matches || fit.identical<.12*fit.matches) continue;
                auto &s=training[omp_get_thread_num()];
                for(int i=3;i+3<(int)fit.target_pos.size();i+=3) {
                    int j=fit.target_pos[i];
                    if(j>=3 && j+3<(int)raw[t].size())
                        s.add(raw[q][i],raw[t][j],1./std::sqrt(1.+take));
                }
            }
        }
        model.fit(training);position.resize(count);
        #pragma omp parallel for schedule(dynamic,16)
        for(int q=0;q<count;++q) {
            position[q].reserve(raw[q].size());
            for(auto &x:raw[q]) position[q].push_back(model.project(x));
        }
    }
    void extend(const std::vector<Protein> &nodes,const std::vector<std::vector<Member>> &examples) {
        #pragma omp parallel for schedule(dynamic,4)
        for(int q=0;q<(int)nodes.size();++q) {
            auto &hits=examples[q];int n=std::min<int>(6,hits.size());
            if(!n) continue;
            const auto &query=nodes[q].seq;
            Profile p(query);auto qr=ContextModel::describe(query);
            for(int k=0;k<n;++k) {
                auto &s=*hits[k*hits.size()/n].seq;
                Trace tr=trace_alignment(p,query,s);
                if(tr.matches<24 || tr.identical>.60f*tr.matches || tr.identical<.12f*tr.matches) continue;
                auto sr=ContextModel::describe(s);
                for(int i=3;i+3<(int)query.size();i+=3) {
                    int j=tr.target_pos[i];
                    if(j>=3 && j+3<(int)s.size())
                        training[omp_get_thread_num()].add(qr[i],sr[j],1./std::sqrt(n));
                }
            }
        }
        model=ContextModel();model.fit(training);
        #pragma omp parallel for schedule(dynamic,8)
        for(int q=0;q<(int)nodes.size();++q) {
            auto raw=ContextModel::describe(nodes[q].seq);
            for(size_t i=0;i<raw.size();++i) position[q][i]=model.project(raw[i]);
        }
    }

};
