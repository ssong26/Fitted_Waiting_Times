// ev: with Monly the angle test M only; otherwise L^(0..want) and H=G*L with derivatives up to min(want,2)
static void ev(const Par&p,const Cof&c,const D&s,int want,Ev&o,bool Monly){D one(1.);D f=expT(-(p.ep*s)),e=expT(-s),g=expT(-(p.et*s)),fi=expT(p.ep*s);bool big=p.et.rng().lo()>.5;D ie(1.),spsi,ds0;if(big){ie=inv(p.et);}else spsi=s*psiT(p.et*s);int n=want+2;
 D eg=e*g,ef=e*f,egf=eg*f,eeg=e*eg,egi=eg*fi;D v=p.v,ep=p.ep,op=one+ep,vp=v+ep,vm=v-ep,ov=one+v;
 D x1[5],x2[5],d[5],Q[5];
 // all components are multiplied by the positive factor exp(s) while eps*exp(s) is small: then they vary less on a cell, and the signs and the quotients below do not change
 const bool sc1=SCE&&!Monly&&s.c[0]<log(1/max(p.eph,1e-300))-SCE;D fE=f,eE=e,efE=ef,egE=eg,egfE=egf,eegE=eeg;if(sc1){fE=expT(s-p.ep*s);eE=one;efE=f;egE=g;egfE=g*f;eegE=eg;}
 D t0=c.w[0]*fE,t1=c.w[1]*eE,t2=c.w[2]*efE,t3=c.w[3]*egE,t4=c.w[4]*egfE;D y0=c.z[0]*fE,y1=c.z[1]*egE,y2=c.z[2]*egfE,y3=c.z[3]*eegE;D h=c.m2*eE*(big?(v*g-one)*ie:one-v*spsi),hv=c.m2*v*egE;
 D P1=c.Ps*f,P2=c.Ss*e,P3=c.Rs*eg;D g0=c.d0*g,g2=c.d2*egi,g3=c.d3*eg;
 if(Monly){x1[0]=t0+t1+t2+t3+t4;x2[0]=y0+y1+y2+y3+h;o.M=p.a10*x1[0]+p.be*(p.a10*x2[0]+p.a20*x1[0])+p.Ch*p.a20*x2[0];return;}
 for(int k=0;k<n;k++){x1[k]=t0+t1+t2+t3+t4;x2[k]=y0+y1+y2+y3+h;Q[k]=P1+P2+P3;if(k==0)Q[k]=Q[k]+AL;d[k]=k==0?(big?AL*ep*ie*((one-ep)-v*vm*g):c.d0*spsi+c.d1)+g2+g3:g0+g2+g3;
  if(k<n-1){t0=-(t0*ep);t1=-t1;t2=-(t2*op);t3=-(t3*v);t4=-(t4*vp);y0=-(y0*ep);y1=-(y1*v);y2=-(y2*vp);y3=-(y3*ov);h=-h-hv;hv=-(hv*v);P1=-(P1*ep);P2=-P2;P3=-(P3*v);if(k>0)g0=-(g0*p.et);g2=-(g2*vm);g3=-(g3*v);}}
 D G[5];auto quad=[&](int i,int j){return x1[i]*x1[j]+p.be*(x1[i]*x2[j]+x1[j]*x2[i])+p.Ch*(x2[i]*x2[j]);};
 G[0]=quad(0,0);G[1]=sc(quad(0,1),2);if(n>2)G[2]=sc(quad(0,2)+quad(1,1),2);if(n>3)G[3]=sc(quad(0,3)+sc(quad(1,2),3),2);if(n>4)G[4]=sc(quad(0,4)+sc(quad(1,3),4)+sc(quad(2,2),3),2);
 auto lder=[&](const D*F,D*k){D i0=inv(F[0]);D r1=F[1]*i0;k[0]=r1;if(want>0){D r2=F[2]*i0;k[1]=r2-r1*r1;if(want>1){D r3=F[3]*i0;k[2]=r3-r1*(r2+sc(k[1],2));if(want>2){D r4=F[4]*i0;k[3]=r4-r1*(r3+sc(k[2],3))-sc(r2*k[1],3);}}}};
 D kd[4],kq[4],kg[4],q[4];lder(d,kd);lder(Q,kq);lder(G,kg);for(int k=0;k<=want;k++){q[k]=kd[k]+sc(kq[k],3);if(k==0)q[k]=q[k]-op;o.L[k]=q[k]+sc(kg[k],-1.5);}
 o.H[0]=q[0]*G[0]+sc(G[1],-1.5);if(want>0)o.H[1]=q[1]*G[0]+q[0]*G[1]+sc(G[2],-1.5);if(want>1)o.H[2]=q[2]*G[0]+sc(q[1]*G[1],2)+q[0]*G[2]+sc(G[3],-1.5);
}
