#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>

#define LENGTH 100

int allowed[5]={4, 5, 6, 9, 10}; /** List of allowed bond lengths between consecutive monomers in the BFM algo. **/

int rand_int (int low, int high) /** Function to generate uniform random integers in [low, high] **/
{
    return (low + (int) ((high-low+1)*rand()/(RAND_MAX+1)));
}

void gen_bonds (int bonds[108][3]) /** Generates the 108 allowed bond vectors in 3D BFM. **/
{
    int x, y, z, dsq, i, j=0, flag;
    for (x=-3; x<=3; x++)
    {
        for (y=-3; y<=3; y++)
        {
            for (z=-3; z<=3; z++)
            {
                dsq= x*x + y*y + z*z;
                flag=0;
                for (i=0; i<5; i++)
                {
                    if (dsq==allowed[i])
                    {
                        flag=1;
                        break;
                    }
                }
                if (flag==1)
                {
                    bonds[j][0]=x;
                    bonds[j][1]=y;
                    bonds[j][2]=z;
                    j++;
                }
            }
        }
    }
}

int saw_check (int N1, int N2, float poly[LENGTH][3], float b[3])
/** Takes a monomer position b[3] and checks for SAW condition with polymer in positions [N1, N2]. **/
{
    float dist;
    int check;
    for (int i=N1; i<=N2; i++)
    {
        dist = 0;
        for (int j=0; j<3; j++)
        {
            dist+= pow((poly[i][j] - b[j]), 2);
        }
        if (sqrt(dist) <= 2)
        {
            check=0;
            break;
        }
        else
        {
            check=1;
        }
    }
    return check;
}

void gen_poly (int N, float poly[LENGTH][3], int bonds[108][3]) /** Randomly generates a polymer of length N. **/
{
    int i, j=0, choice;
    float x[3]={};
    for (i=0; i<3; i++)
    {
        poly[j][i]=0.5;
    }
    do
    {
        choice=rand_int(0, 107);
        for (i=0; i<3; i++)
        {
            x[i]=poly[j][i] + bonds[choice][i];
        }
        if (saw_check(0, j, poly, x)==1)
        {
            j++;
            for (i=0; i<3; i++)
            {
                poly[j][i]=x[i];
            }
        }
    }while (j<N-1);
}

void gen_moves (int moves[6][3]) /** Generates the six possible elementary monomer moves in 3D BFM. **/
{
    int ctr=0;
    for (int i=-1; i<=1; i++)
    {
        for (int j=-1; j<=1; j++)
        {
            for (int k=-1; k<=1; k++)
            {
                if(abs(i)+ abs(j)+ abs(k)==1)
                {
                    moves[ctr][0]=i;
                    moves[ctr][1]=j;
                    moves[ctr][2]=k;
                    ctr++;
                }
            }
        }
    }
}

int dist_check(float a[3], float b[3], float c[3])
/** Checks that after elementary monomer move, the monomer i is still an allowed distance away from its neighbours i-1, i+1. **/
{
    int flag=0, flag1=0, flag2=0;
    float dist1=0.0, dist2=0.0;
    for (int i=0; i<3; i++)
    {
        dist1+= pow(a[i]-b[i], 2);
        dist2+= pow(c[i]-b[i], 2);
    }
    for (int i=0; i<5; i++)
    {
        if (dist1==allowed[i])
        {
            flag1=1;
        }
        if (dist2==allowed[i])
        {
            flag2=1;
        }
        if (flag1==1 && flag2==1)
        {
            flag=1;
            break;
        }
    }
    return (flag);
}

void mc_sweep (int N, float poly[LENGTH][3], int moves[6][3])
/** Does an MC-sweep for the polymer, generates new configuration**/
{
    int choice1, choice2, dist_flag=0, saw_flag=0, ctr=0;
    float x[3]={}, n1[3]={}, n2[3]={};
    do
    {
        choice1=rand_int(0, N-1);
        choice2=rand_int(0, 5);
        for (int i=0; i<3; i++)
        {
            x[i]=poly[choice1][i] + moves[choice2][i];
            if (choice1==0)
            {
                n1[i]=n2[i]=poly[1][i];
            }
            else if (choice1==N-1)
            {
                n1[i]=n2[i]=poly[N-2][i];
            }
            else
            {
                n1[i]=poly[choice1-1][i];
                n2[i]=poly[choice1+1][i];
            }
        }
        dist_flag=dist_check(n1, x, n2);
        if (saw_check(0, choice1-1, poly, x)==1 && saw_check(choice1+1, N-1, poly, x)==1)
        {
            saw_flag=1;
        }
        if (saw_flag==1 && dist_flag==1)
        {
            ctr++;
            for (int i=0; i<3; i++)
            {
                poly[choice1][i]=x[i];
            }
        }
    }while (ctr<N);
}

void find_com(int N, float centre[3], float poly[LENGTH][3]) /** Finds centre of mass of polymer config. **/
{
    for (int j=0; j<3; j++)
    {
        centre[j]=0.0;
        for (int i=0; i<N; i++)
        {
            centre[j]+=poly[i][j];
        }
        centre[j] /= N;
    }
}

float find_end2end (int N, float poly[LENGTH][3]) /** Finds end-to-end distance squared of polymer config.**/
{
    float rsq=0.0;
    for (int i=0; i<3; i++)
    {
        rsq+=pow(poly[N][i] - poly[0][i], 2);
    }
    return rsq;
}

int main()
{
    int bonds[108][3]={}, moves[6][3]={}, N=100, COM_runs=100, COM_length=100, MC_runs=10000, i, j, ctr, mc_flag;
    float poly[LENGTH][3]={}, centre[3]={}, r2sq=0.0;
    FILE*fp1=NULL;
    FILE*fp2=NULL;
    FILE*fp3=NULL;
    fp1=fopen("bfm_polymer.txt", "w");
    fp2=fopen("bfm_com.txt", "w");
    fp3=fopen("bfm_end2endN.txt", "w");
    srand(time(NULL));
    gen_bonds(bonds);
    gen_moves(moves);
    gen_poly(N, poly, bonds);
    for (i=0; i<N; i++) /** This loop prints out a representative polymer configuration, shown in bfm_polymer.png **/
    {
        for (j=0; j<3; j++)
        {
            fprintf(fp1, "%f\t", poly[i][j]);
        }
        fprintf(fp1, "\n");
    }
    for (i=1; i<=COM_runs; i++)
    /** This loop tracks the centre of mass of polymer of length N=100 over a 100 MC steps, shown in bfm_poly_com.png**/
    {
        find_com(COM_length, centre, poly);
        for (j=0; j<3; j++)
        {
            fprintf(fp2, "%f\t", centre[j]);
        }
        fprintf(fp2, "\n");
        ctr=0;
        mc_sweep(COM_length, poly, moves);
    }
    for (N=28; N<=100; N++)
    /** This loop plots out end to end distance squared, averaged over 10000 MC-steps, for polymers in the range N=[28,100] **/
    {
        gen_poly (N, poly, bonds);
        r2sq=find_end2end(N, poly);
        for (i=1; i<=MC_runs; i++)
        {
            mc_sweep(N, poly, moves);
            r2sq+= find_end2end(N, poly);
        }
        r2sq /= MC_runs+1;
        fprintf(fp3, "%d \t %f\n", N, r2sq);
    }
    fclose(fp1);
    fclose(fp2);
    fclose(fp3);
    return 0;
}
