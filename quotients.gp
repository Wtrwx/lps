quotients(m,n)={
  my(A=m^5,B=n^5);
  return([[25*A*B,50*A*B,5*B*(A+4*B)],[25*B*A,50*B*A,5*A*(B+4*A)],[5*B*(A+4*B),-50*A*B,5*A*(4*A+B)]]);
}
ranks(m,n)={
  my(L=quotients(m,n),a,b,c,ec,r,t);
  for(i=1,3,
    [a,b,c]=L[i];
    ec=ellinit([0,b,0,a*c,0]);
    t=elltors(ec);
    r=ellrank(ec);
    print(m,"/",n,"  ",i,"  ",r[1]," ",r[2]," ",r[3],"  tors ",t[1]," ",t[2],"  ",gettime());
  );
}
