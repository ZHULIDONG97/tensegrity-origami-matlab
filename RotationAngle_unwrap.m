function Rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,Rotangle_iter)
%ROTATIONANGLE_UNWRAP Compute crease angles continuous with prior values.

Rotangle=zeros(nei,1);
Rotangle_end=Rotangle_iter(:,end);
for i=1:nei

i1=iRotation(i,1);
i2=iRotation(i,2);
i3=iRotation(i,3);
i4=iRotation(i,4);

x1=x(i1);  y1=y(i1);  z1=z(i1);
x2=x(i2);  y2=y(i2);  z2=z(i2);
x3=x(i3);  y3=y(i3);  z3=z(i3);
x4=x(i4);  y4=y(i4);  z4=z(i4);

rij=[x1-x2,y1-y2,z1-z2];
rkj=[x3-x2,y3-y2,z3-z2];
rkl=[x3-x4,y3-y4,z3-z4];

m=cross(rkj,rij);
n=cross(rkj,rkl);

lrkj=norm(rkj);

rotangle=atan2((cross(n,m)/rkj)*lrkj,dot(n,m));

rotangle_end=Rotangle_end(i);

dif=rotangle-rotangle_end;
if abs(dif)>pi
    if dif<=0
       Rotangle(i)= rotangle+2*pi;
    else
       Rotangle(i)= rotangle-2*pi;
    end
else
   Rotangle(i)=rotangle;
end

end

end
