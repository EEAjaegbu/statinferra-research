# Independent analytical reference, prepared for the archive.
print(c(Central_1=pnorm(1)-pnorm(-1),Central_2=pnorm(2)-pnorm(-2),Central_3=pnorm(3)-pnorm(-3),At_most_1=pnorm(1),Above_2=pnorm(2,lower.tail=FALSE),Exactly_0=0,Central_2_5=pnorm(2.5)-pnorm(-2.5),Initial_upper=pnorm(-0.99999980961110602,lower.tail=FALSE)),digits=12)
print(qnorm(c(.024,.975)),digits=12)
