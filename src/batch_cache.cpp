// Internal candidate backend. The historical numerical core is unchanged.
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <memory>
#include <vector>
#include <algorithm>
arma::vec gewr_weights_cpp(const arma::vec&, const arma::vec&, double, double);

namespace gewr_batch {
struct Local {
  double ess=0, condition=R_PosInf;
  std::string status="invalid_weights";
  arma::mat U,V; arma::vec s,rootw; arma::rowvec scales,x0;
};
struct Group { arma::uvec train,test; std::vector<Local> local; };
struct Bank {
  arma::mat X,dg,de; std::vector<std::unique_ptr<Group>> groups;
  double bytes,cap,applications=0,svds=0,solves=0,batches=0,preparations=0;
  Bank(const arma::mat& x,const arma::mat& g,const arma::mat& e,int slots,double limit)
    :X(x),dg(g),de(e),groups(slots),bytes(8.0*(x.n_elem+g.n_elem+e.n_elem)),cap(limit) {}
};
Bank& bank(SEXP p) {
  if(TYPEOF(p)!=EXTPTRSXP || R_ExternalPtrTag(p)!=Rf_install("gewr.batch.cache.v1") ||
     !R_ExternalPtrAddr(p)) Rcpp::stop("Invalid/expired batch cache; rebuild in this R session");
  return *Rcpp::XPtr<Bank>(p);
}
void indices(const arma::uvec& v,arma::uword n) {
  if(!v.n_elem || v.max()>=n || arma::unique(v).eval().n_elem!=v.n_elem)
    Rcpp::stop("Invalid/duplicate cache indices");
}
Rcpp::List predict(Bank& b,unsigned int slot,const arma::vec& y) {
  if(slot>=b.groups.size() || !b.groups[slot] || y.n_elem!=b.X.n_rows || !y.is_finite())
    Rcpp::stop("Invalid cache prediction");
  ++b.applications; const auto& g=*b.groups[slot]; arma::vec yt=y.elem(g.train);
  const arma::uword n=g.local.size(),p=b.X.n_cols;
  arma::vec pred(n),ess(n),condition(n); arma::mat beta(n,p); Rcpp::CharacterVector status(n);
  for(arma::uword j=0;j<n;++j) {
    const auto& f=g.local[j]; arma::vec bj(p);bj.fill(NA_REAL);double out=NA_REAL;
    if(f.status=="ok") {
      bj=(f.V*((f.U.t()*(yt%f.rootw))/f.s))/f.scales.t();
      out=arma::as_scalar(f.x0*bj); ++b.solves;
    }
    pred[j]=out;ess[j]=f.ess;condition[j]=f.condition;beta.row(j)=bj.t();status[j]=f.status;
  }
  return Rcpp::List::create(Rcpp::_["prediction"]=pred,Rcpp::_["coefficients"]=beta,
    Rcpp::_["ess"]=ess,Rcpp::_["condition"]=condition,Rcpp::_["status"]=status);
}
}

// [[Rcpp::export(rng = false)]]
SEXP gewr_batch_create_cpp(const arma::mat& X,const arma::mat& dg,const arma::mat& de,
                          int slots,double cap) {
  const auto n=X.n_rows;
  if(!n || !X.n_cols || !X.is_finite() || dg.n_rows!=n || dg.n_cols!=n ||
     de.n_rows!=n || de.n_cols!=n || !dg.is_finite() || !de.is_finite() ||
     arma::any(arma::vectorise(dg)<0) || arma::any(arma::vectorise(de)<0) || slots<1 ||
     !std::isfinite(cap) || cap<8.0*(X.n_elem+dg.n_elem+de.n_elem))
    Rcpp::stop("Invalid cache dimensions or numeric memory cap");
  return Rcpp::XPtr<gewr_batch::Bank>(new gewr_batch::Bank(X,dg,de,slots,cap),true,
    Rf_install("gewr.batch.cache.v1"));
}

// [[Rcpp::export(rng = false)]]
void gewr_batch_prepare_cpp(SEXP pointer,unsigned int slot,const arma::uvec& train,
  const arma::uvec& test,double hg,double he,double min_ess,double tolerance) {
  auto& b=gewr_batch::bank(pointer);gewr_batch::indices(train,b.X.n_rows);gewr_batch::indices(test,b.X.n_rows);
  if(slot>=b.groups.size() || b.groups[slot] || !(hg>0) || !(he>0) ||
     !(min_ess>=0) || !std::isfinite(min_ess) || !(tolerance>0) || tolerance>=1)
    Rcpp::stop("Invalid/duplicate cache preparation");
  const double p=b.X.n_cols,m=train.n_elem;
  // Upper bound includes all retained numeric factors, indices and temporary X/A.
  const double retained=8.0*test.n_elem*(m*p+p*p+p+m+2*p)+
    sizeof(arma::uword)*(train.n_elem+test.n_elem);
  if(b.bytes+retained+16.0*m*p>b.cap)Rcpp::stop("Cache numeric memory cap exceeded");
  auto group=std::make_unique<gewr_batch::Group>();group->train=train;group->test=test;
  arma::mat Xt=b.X.rows(train);group->local.reserve(test.n_elem);
  double payload=sizeof(arma::uword)*(train.n_elem+test.n_elem);
  for(arma::uword j=0;j<test.n_elem;++j) {
    if(j%64==0)Rcpp::checkUserInterrupt(); gewr_batch::Local f;
    arma::vec g=b.dg.row(test[j]).t(),e=b.de.row(test[j]).t();
    arma::vec w=gewr_weights_cpp(g.elem(train),e.elem(train),hg,he);
    const double maximum=w.max();
    if(maximum>0) {
      w/=maximum;w/=arma::accu(w);f.ess=1/arma::dot(w,w);
      if(f.ess+1e-10<min_ess)f.status="low_ess";
      else {
        f.scales=arma::sqrt(w.t()*arma::square(Xt));
        if(!f.scales.is_finite() || arma::any(f.scales<1e-14))f.status="rank_deficient";
        else {
          arma::mat A=Xt;A.each_row()/=f.scales;A.each_col()%=arma::sqrt(w);++b.svds;
          if(!arma::svd_econ(f.U,f.s,f.V,A) || f.s.n_elem<Xt.n_cols || f.s.min()<=0)
            f.status="rank_deficient";
          else {
            f.condition=f.s.max()/f.s.min();
            if(f.s.min()<=tolerance*f.s.max())f.status="rank_deficient";
            else {f.rootw=arma::sqrt(w);f.x0=b.X.row(test[j]);f.status="ok";}
          }
        }
      }
    }
    payload+=8.0*(f.U.n_elem+f.V.n_elem+f.s.n_elem+f.rootw.n_elem+f.scales.n_elem+f.x0.n_elem);
    group->local.push_back(std::move(f));
  }
  b.bytes+=payload;b.groups[slot]=std::move(group);++b.preparations;
}

// [[Rcpp::export(rng = false)]]
Rcpp::List gewr_batch_predict_cpp(SEXP pointer,unsigned int slot,const arma::vec& y) {
  return gewr_batch::predict(gewr_batch::bank(pointer),slot,y);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List gewr_batch_cv_cpp(SEXP pointer,const Rcpp::IntegerMatrix& slots,
                            const Rcpp::List& targets,const arma::vec& y) {
  auto& b=gewr_batch::bank(pointer);const int K=slots.nrow(),G=slots.ncol(),n=b.X.n_rows;
  if(K<1 || G<1 || targets.size()!=K || y.n_elem!=b.X.n_rows || !y.is_finite())
    Rcpp::stop("Invalid batched CV dimensions");
  if(b.bytes+32.0*n*G>b.cap)Rcpp::stop("Batch output exceeds numeric memory cap");
  std::vector<arma::uvec> test;std::vector<int> seen(n,0);Rcpp::IntegerVector training_n(n);
  for(int k=0;k<K;++k) {
    arma::uvec t=Rcpp::as<arma::uvec>(targets[k]);gewr_batch::indices(t,n);
    for(arma::uword id:t)if(++seen[id]!=1)Rcpp::stop("Duplicate CV target");
    for(int g=0;g<G;++g) {
      int s=slots(k,g);
      if(s<0 || static_cast<size_t>(s)>=b.groups.size() || !b.groups[s])Rcpp::stop("Unprepared batch slot");
      const auto& q=*b.groups[s];
      if(q.test.n_elem!=t.n_elem || !arma::all(q.test==t))Rcpp::stop("Cached target order differs");
      for(arma::uword id:t)if(arma::any(q.train==id))Rcpp::stop("CV training/target leakage");
      for(arma::uword id:t)training_n[id]=q.train.n_elem;
    }
    test.push_back(std::move(t));
  }
  ++b.batches;Rcpp::NumericMatrix prediction(n,G),ess(n,G),condition(n,G);
  Rcpp::CharacterMatrix status(n,G);
  std::fill(prediction.begin(),prediction.end(),NA_REAL);std::fill(ess.begin(),ess.end(),NA_REAL);
  std::fill(condition.begin(),condition.end(),NA_REAL);std::fill(status.begin(),status.end(),NA_STRING);
  for(int g=0;g<G;++g)for(int k=0;k<K;++k) {
    if((g*K+k)%128==0)Rcpp::checkUserInterrupt();
    Rcpp::List f=gewr_batch::predict(b,slots(k,g),y);
    Rcpp::NumericVector p=f["prediction"],e=f["ess"],c=f["condition"];Rcpp::CharacterVector s=f["status"];
    for(arma::uword j=0;j<test[k].n_elem;++j) {
      auto i=test[k][j];prediction(i,g)=p[j];ess(i,g)=e[j];condition(i,g)=c[j];status(i,g)=s[j];
    }
  }
  return Rcpp::List::create(Rcpp::_["prediction"]=prediction,Rcpp::_["ess"]=ess,
    Rcpp::_["condition"]=condition,Rcpp::_["status"]=status,Rcpp::_["training_n"]=training_n,
    Rcpp::_["logical_calls"]=K*G);
}

// [[Rcpp::export(rng = false)]]
Rcpp::List gewr_batch_info_cpp(SEXP pointer) {
  auto& b=gewr_batch::bank(pointer);Rcpp::IntegerVector statuses(3);
  for(const auto& g:b.groups)if(g)for(const auto& f:g->local)
    ++statuses[f.status=="ok"?0:f.status=="low_ess"?1:2];
  return Rcpp::List::create(Rcpp::_["prepared_groups"]=b.preparations,
    Rcpp::_["SVD_preparations"]=b.svds,Rcpp::_["applications"]=b.applications,
    Rcpp::_["local_response_solves"]=b.solves,Rcpp::_["CV_batches"]=b.batches,
    Rcpp::_["numeric_payload_bytes"]=b.bytes,Rcpp::_["numeric_cap_bytes"]=b.cap,
    Rcpp::_["prepared_statuses"]=statuses);
}
