#include<stdio.h>
#include<stdlib.h>
#include<math.h>

#define MAX 100 //数组的最大维数为100
#define ZERO 0.000000001 

int Direct( int n, double a[][MAX], double b[] )
{
   double L[MAX][MAX],U[MAX][MAX];
   double y[MAX];
   int i,j,k;
   double t;
   for(i=0;i<n;i++)
   {
       //初始化LU矩阵： 
       L[i][i]=1;
       U[0][i]=a[0][i];
       for(j=i+1;j<n;j++)
       {
          L[i][j]=0;
          U[j][i]=0;
       }
   }
   for(i=0;i<n;i++)
   {
       //求L矩阵的解： 
       for(k=i+1;k<n;k++)
       {
           t=0;
           for(j=0;j<i;j++)
              t=t+L[k][j]*U[j][i];
           t=a[k][i]-t;
           if(t!=0&&U[i][i]==0)//判断分母是否为零
           return 0;
           L[k][i]=t/U[i][i];
       }
       //求U矩阵的解： 
       for(k=i+1;k<n;k++)
       {
           t=0;
           for(j=0;j<=i;j++)
             t=t+L[i+1][j]*U[j][k];
           t=a[i+1][k]-t;
           U[i+1][k]=t/L[i+1][i+1];
       }
   }
   //求LY=b的解： 
   for(i=0;i<n;i++)
   {
       t=0;
       for(j=0;j<i;j++)
        t=t+L[i][j]*y[j];
       y[i]=b[i]-t;
   }

    //通过回代法求UX=Y的解，并把得到的解赋值给b[]： 
   for(i=n-1;i>=0;i--)
   {
       t=0;
       for(j=i+1;j<n;j++)
        t=t+U[i][j]*b[j];
       t=y[i]-t;
      if(t!=0&&U[i][i]==0)//判断分母是否为零
        return 0;
      b[i]=t/U[i][i];
   }
   return 1;
}
int main()
{
  int n, i, j;
  double a[MAX][MAX], b[MAX];
  printf("请依次输入方阵的阶数、方阵元素、矩阵B的元素；\n");
  while ( scanf("%d", &n) != EOF ) { //读取测试用例 
    for ( i=0; i<n; i++ ) {
      for ( j=0; j<n; j++ )
        scanf("%lf", &a[i][j]);
      scanf("%lf", &b[i]);
    }
    //输出直接法的解
    if ( Direct(n, a, b) ) {
      printf("方程的解为：\n");
      for ( j=0; j<n; j++ )
        printf("%.8lf\n", b[j]);
    }
    else
      printf("Doolittle方法无法求得。\n");
    printf("\n");
  }
  return 0;
}


