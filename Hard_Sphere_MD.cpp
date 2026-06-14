#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <iomanip>
using namespace std;

struct particle {
    double rx, ry,rz ;
    double vx, vy,vz ;
};

int main()
{
    cout << fixed << setprecision(15);

    int N=144;
    double sigma = 0.1;
    double sigma_sq= sigma*sigma;
    double timebig = 1e10;
    vector<particle> p(N);
    vector<vector<particle>> trajectory;
    vector<vector<int>> trajectory_flag;
    vector<int> flag(N,0);
    vector<double> col_time(N,timebig);
    vector<int> col_partner(N,-1);

    int n_side = ceil(cbrt(N));
    double spacing = 1.0 / n_side;

    int count = 0;
    for(int ix = 0; ix < n_side && count < N; ix++ )
    {
        for(int iy = 0; iy < n_side && count < N; iy++)
        {
            for(int iz = 0; iz < n_side && count < N; iz++)
            {
                p[count].rx = (ix + 0.5) * spacing;
                p[count].ry = (iy + 0.5) * spacing;
                p[count].rz = (iz + 0.5) * spacing;

                count++;
            }
        }
    }



    //assigning velocities after positions are accepted
    for(int i = 0; i < N; i++)
    {
        p[i].vx = ((double)rand() / RAND_MAX - 0.5)/10.0;
        p[i].vy = ((double)rand() / RAND_MAX - 0.5)/10.0;
        p[i].vz = ((double)rand() / RAND_MAX - 0.5)/10.0;
    }

    trajectory.push_back(p);
    trajectory_flag.push_back(flag);

    for (int i=0; i < N-1; i++)
    {
        for (int j=i+1; j<N; j++)
        {
            double rxij = p[i].rx - p[j].rx;
            double ryij = p[i].ry - p[j].ry;
            double rzij = p[i].rz - p[j].rz;

            double vxij = p[i].vx - p[j].vx;
            double vyij = p[i].vy - p[j].vy;
            double vzij = p[i].vz - p[j].vz;

            rxij -= round(rxij);
            ryij -= round(ryij);
            rzij -= round(rzij);

            double bij = rxij*vxij + ryij*vyij + rzij*vzij;
            double rij_sq = rxij*rxij + ryij*ryij + rzij*rzij;

            if(bij < 0 && rij_sq > sigma_sq)
            {
                double vij_sq = vxij*vxij + vyij*vyij + vzij*vzij;
                double D = bij*bij - vij_sq*(rij_sq - sigma_sq);

                if(D > 0)
                {
                    double tij = (-bij - sqrt(D)) / vij_sq;

                    if(tij > 0.0)
                    {
                        if(tij < col_time[i])
                        {
                            col_time[i] = tij;
                            col_partner[i] = j;
                        }
                        if(tij < col_time[j])
                        {
                            col_time[j] = tij;
                            col_partner[j] = i;
                        }
                    }
                }
            }
        }
    }

    double earliest_time;       
    int i_collision;
    int j_collision;

    for (int steps=0; steps<400; steps++)
    {
        earliest_time = timebig;
        i_collision = -1;
        for (int k=0; k<N; k++)
        {
            if(col_time[k] < earliest_time)
            {
                earliest_time = col_time[k];
                i_collision = k;
            }
        }
        if(i_collision == -1)
        {
            //cout << "No collision found.\n";
            break;
        }

        j_collision = col_partner[i_collision];
        //cout << "Collision " << steps + 1 << ": Particle " << i_collision << " collides with particle " << j_collision   << " at time " << earliest_time << endl;

    //moving system forward

        for (int k = 0; k < N; k++)
        {
            if(col_time[k] < timebig)
            {
                col_time[k] = col_time[k] - earliest_time;
            }

            p[k].rx = p[k].rx + p[k].vx*earliest_time;
            p[k].ry = p[k].ry + p[k].vy*earliest_time;
            p[k].rz = p[k].rz + p[k].vz*earliest_time;

            p[k].rx -= round(p[k].rx);
            p[k].ry -= round(p[k].ry);
            p[k].rz -= round(p[k].rz);
        }

    // Performing collision

        double rxij = p[i_collision].rx - p[j_collision].rx;
        double ryij = p[i_collision].ry - p[j_collision].ry;
        double rzij = p[i_collision].rz - p[j_collision].rz;

        double vxij = p[i_collision].vx - p[j_collision].vx;
        double vyij = p[i_collision].vy - p[j_collision].vy;
        double vzij = p[i_collision].vz - p[j_collision].vz;

        rxij -= round(rxij);
        ryij -= round(ryij);
        rzij -= round(rzij);

        double bij = rxij*vxij + ryij*vyij + rzij*vzij;

        double factor = bij / sigma_sq;

        p[i_collision].vx = p[i_collision].vx - factor*rxij;
        p[i_collision].vy = p[i_collision].vy - factor*ryij;
        p[i_collision].vz = p[i_collision].vz - factor*rzij;

        p[j_collision].vx = p[j_collision].vx + factor*rxij;
        p[j_collision].vy = p[j_collision].vy + factor*ryij;
        p[j_collision].vz = p[j_collision].vz + factor*rzij;

    // now velocity of 2  particles that collided are updated, we can calculate the next collision and update collision table

        int II = i_collision;
        int JJ = j_collision;
        fill(flag.begin(), flag.end(), 0);
        flag[II] = 1;
        flag[JJ] = 1;

        for(int i=0 ; i<N; i++)
        {
            if(i == II || col_partner[i] == II || i == JJ || col_partner[i] == JJ)
            {
                col_time[i] = timebig;
                col_partner[i] = -1;

                for(int j = 0; j<N; j++)
                {
                    if(j != i)
                    {
                    
                        double rxij = p[i].rx - p[j].rx;
                        double ryij = p[i].ry - p[j].ry;
                        double rzij = p[i].rz - p[j].rz;

                        double vxij = p[i].vx - p[j].vx;
                        double vyij = p[i].vy - p[j].vy;
                        double vzij = p[i].vz - p[j].vz;

                        rxij -= round(rxij);
                        ryij -= round(ryij);
                        rzij -= round(rzij);

                        double bij =
                            rxij * vxij +
                            ryij * vyij +
                            rzij * vzij;

                        double rij_sq =
                            rxij * rxij +
                            ryij * ryij +
                            rzij * rzij;

                        if(bij < 0 && rij_sq > sigma_sq)
                        {
                            double vij_sq =
                                vxij * vxij +
                                vyij * vyij +
                                vzij * vzij;

                            double D =
                                bij * bij
                                - vij_sq * (rij_sq - sigma_sq);
                            
                            if(D > 0)
                            {
                                double tij =
                                    (-bij - sqrt(D)) / vij_sq;

                                if(tij > 0.0)
                                {
                                    if(tij < col_time[i])
                                    {
                                        col_time[i] = tij;
                                        col_partner[i] = j;
                                    }

                                    if(tij < col_time[j])
                                    {
                                        col_time[j] = tij;
                                        col_partner[j] = i;
                                    }
                                }
                            }
                        }   
                    }
                }
            }
        }
    trajectory.push_back(p);
    trajectory_flag.push_back(flag);
    }

    ofstream fout("trajectory.xyz");
    for(int frame = 0; frame < trajectory.size(); frame++)
    {
        fout << N << "\n";
        fout << "Properties=species:S:1:pos:R:3:flag:I:1\n";

        for(int i = 0; i < N; i++)
        {
            fout << "P " << trajectory[frame][i].rx << " "<< trajectory[frame][i].ry << " " << trajectory[frame][i].rz << " " << trajectory_flag[frame][i] << "\n";
        }
    }
    fout.close();
    return 0;
}