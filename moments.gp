mom(N)={
 my(w='w+O('w^(2*N+5)), t='t+O('t^3),L=1/2+O('t),f=0,r,A,B,C,h,p,o,mu,g,u,d);
 L=1/2+t/8+t^2/16;
 for(i=1,2*N+5,
   h=w*L;
   f=(12/100+219/100*t+3/10*f)*h-(16/1000+809/1000*t+209/1000*t*t+8/100*f+46/100*t*f+f*f/10)*h*h;
   L=(1+5*h/2)^2/2-w*L^2*(2/5+3/10*t+f)+t*L^2/2;
 );
 mu=vector(2*N+2,i,polcoef(polcoef(f,i,'w),0,'t));
 g=vector(2*N+2,i,polcoef(polcoef(f,i,'w),1,'t));
 print(vector(3,i,polcoef(f,i,'w)));
 for(n=0,N,
   p=concat(if(n,Vec(matsolve(matrix(n,n,i,j,mu[i+j-1]),-vector(n,i,mu[i+n])~)),[]),[1]);
   A=sum(i=1,n+1,p[i]*mu[i+n]);B=sum(i=1,n+1,p[i]*g[i]);C=9/32;
   print(n," ",A*1.," ",B*1.," ",B/sqrt(4*A*C)," ",issquare(B^2-4*A*C)," ",if(n<5,p,0));
 );
}
