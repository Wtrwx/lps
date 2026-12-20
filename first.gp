[x,w,A,Z,d]=['x,'w,'A,'Z,'d];
chD(k,j)={prod(i=0,j-1,k-i)/j!}
expansion()={
 my(w='w,x='x,A='A,d='d,k=d+1,C=(d^2-1)/(3*d),r=4/d+2*C*w,H=(1-d^2)/6,P=0,L=8/d^2,y=0,h,z=w,V=0,B,Q,R);
 for(j=0,7,for(i=0,6,for(l=0,min(j,7-i),if((l+i)%2==1&&j+i<=7,
   V+=chD(k,2*j)/k*chD(k-2*j,i)*(-1)^i*binomial(j,l)*'Z^(j-l)*r^l/2^j*(w*w*x)^((i+l-1)/2)
 ))));
 for(j=2,6,
   P=polcoef(subst(V,'Z,z),j,w);
   z-=P*w^j/H;
 );
 z=(z-w)/w^2;
 print("alpha,gamma ",polcoef(z,0,w));
 z-=polcoef(z,0,w);
 for(i=1,5,
  h=w*L;
  y=sum(j=1,4,polcoef(z,j,w)*h^j);
  y=sum(j=1,4,sum(l=0,4-j,polcoef(polcoef(y,j,w),l,x)*x^l)*w^j);
  L=((4/d+2*C*h)^2+x*L^2)/2-w*L^2*((d*d-4)/30+8*(d-3)*(2*d+1)/(15*d*d)*x+y);
  L=sum(j=0,3,sum(l=0,3-j,polcoef(polcoef(L,j,w),l,x)*x^l)*w^j);
 );
 my(f=vector(4,i,polcoef(polcoef(y,i,w),0,x)),g=vector(3,i,polcoef(polcoef(y,i,w),1,x)),u=vector(2,i,polcoef(polcoef(y,i,w),2,x)),v=polcoef(polcoef(y,1,w),3,x));
 if(subst(g[1],d,4)!=111/100 || subst(u[1],d,4)!=9/32,error("wrong variable ordering"));
 B=-(A*f[2]+g[1])/f[1];
 Q=A*(B*f[2]+A*f[3]+g[2])+u[1];
 R=A^2*(B*f[3]+A*f[4]+g[3])+A*u[2]-B*u[1]+v;
 print("resultant ",factor(polresultant(Q,R,A)));
}
expansion()
