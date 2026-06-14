#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>
#include <iomanip>
using namespace std;

struct particle {
    double vx, vy, vz;
    double rx, ry, rz;
    double fx, fy, fz;
    double ax, ay, az;
};

int main()
{
    cout << fixed << setprecision(15);
    int nsteps = 1000;
    int N = 144;
    double dt = 0.001;
    double mass=1;
    vector<particle> p(N);
    double epsilon = 1;
    double sigma = 0.1;
    double V = 0;
    double r_o = pow(2, 1.0/6.0) * sigma;
    vector<vector<particle>> trajectory;

    //initializing positions
    int n_side = 6.0;
    double spacing = 1.0 / n_side;
    cout << "spacing = " << spacing << endl;

    int count = 0;
    for (int ix = 0; ix < n_side && count < N; ix++)
    {
        for (int iy = 0; iy < n_side && count < N; iy++)
        {
            for (int iz = 0; iz < n_side && count < N; iz++)
            {
                p[count].rx = (ix + 0.5) * spacing;
                p[count].ry = (iy + 0.5) * spacing;
                p[count].rz = (iz + 0.5) * spacing;

                count++;
            }
        }
    }


    // assiging random velocities between -0.5 and 0.5
    for (int i = 0; i < N; i++)
    {
        p[i].vx = ((double)rand() / RAND_MAX - 0.5);
        p[i].vy = ((double)rand() / RAND_MAX - 0.5);
        p[i].vz = ((double)rand() / RAND_MAX - 0.5);
    }

    for (int i = 0; i <N; i++)
    {
        p[i].fx = 0;
        p[i].fy = 0;
        p[i].fz = 0;
    }

    trajectory.push_back(p); //initital frame of trajectory

    for (int steps=0; steps < nsteps; steps++)
    {
        for (int i = 0; i <N; i++)
        {
            p[i].fx = 0;
            p[i].fy = 0;
            p[i].fz = 0;
        }
        for (int i=0; i<N-1; i++)   
        {
            for (int j=i+1; j<N; j++)
            {
                double rxij = p[i].rx - p[j].rx;
                double ryij = p[i].ry - p[j].ry;
                double rzij = p[i].rz - p[j].rz;

                rxij -= round(rxij);
                ryij -= round(ryij);
                rzij -= round(rzij);

                double rij_sq = rxij * rxij + ryij * ryij + rzij * rzij;
                double rij = sqrt(rij_sq);
                double rij_inv = 1/rij;

                if (rij > 1e-12 && rij < 0.5)
                {
                    
                    double F_ij = 24*epsilon*(2*pow(sigma*rij_inv,12) - pow(sigma*rij_inv,6))*rij_inv;
                    
                    double F_ij_x = F_ij * rxij / rij;
                    double F_ij_y = F_ij * ryij / rij;
                    double F_ij_z = F_ij * rzij / rij;

                    p[i].fx += F_ij_x;
                    p[i].fy += F_ij_y;
                    p[i].fz += F_ij_z;

                    p[j].fx -= F_ij_x;
                    p[j].fy -= F_ij_y;
                    p[j].fz -= F_ij_z;

                }
            }
        }

        for (int i=0; i<N;i++)
        {
            p[i].ax = p[i].fx / mass;
            p[i].ay = p[i].fy / mass;
            p[i].az = p[i].fz / mass;
        }
        for (int i=0; i<N; i++)
        {
            double vx_old = p[i].vx;
            double vy_old = p[i].vy;
            double vz_old = p[i].vz;
            
            
            p[i].vx += p[i].ax * dt;
            p[i].vy += p[i].ay * dt;
            p[i].vz += p[i].az * dt;

            p[i].rx += vx_old * dt;
            p[i].ry += vy_old * dt;
            p[i].rz += vz_old * dt;
        }
        for(int i=0; i<N; i++)
        {
            if(isnan(p[i].rx) || isnan(p[i].ry) || isnan(p[i].rz))
            {
                cout << "NaN detected at step "
                    << steps
                    << " particle "
                    << i    
                    << endl;
                return 0;
            }
        }
        for (int i=0; i<N; i++)
        {
            p[i].rx -= floor(p[i].rx);
            p[i].ry -= floor(p[i].ry);
            p[i].rz -= floor(p[i].rz);
        }
        trajectory.push_back(p);
    }
    ofstream fout("LJ_Forward_Euler_trajectory.xyz");
    for (int fram=0; fram<trajectory.size(); fram++)
    {
        fout << N << "\n";
        fout << "Properties=species:S:1:pos:R:3\n";

        for (int i = 0; i < N; i++)
        {
            fout << "P " << trajectory[fram][i].rx << " "<< trajectory[fram][i].ry << " " << trajectory[fram][i].rz << "\n";
        }
    }


    fout.close();
    cout << "count = " << count << endl;
    return 0;
}
