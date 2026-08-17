#include <omp.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>

using namespace std;

// const int MIN_OVERLAP = 1;

//---------------------------------------------------------
// Z Algorithm
//---------------------------------------------------------
int compute_z(const string &s, int special_char_location)
{
    int n = s.length();

    vector<int> z(n, 0);

    int maximum = 0;

    int L = 0, R = 0;

    for(int i = 1; i < n; i++)
    {
        // Case 1
        if(i > R)
        {
            L = R = i;

            while(R < n && s[R - L] == s[R])
                R++;

            z[i] = R - L;

            R--;
        }

        // Case 2
        else
        {
            int k = i - L;

            if(z[k] < R - i + 1)
            {
                z[i] = z[k];
            }
            else
            {
                L = i;

                while(R + 1 < n &&
                      s[R + 1 - L] == s[R + 1])
                    R++;

                z[i] = R - L + 1;
            }
        }

        if(z[i] > maximum &&
           i > special_char_location &&
           i + z[i] == n)
        {
            maximum = z[i];
        }
    }

    return maximum;
}

//---------------------------------------------------------
// Main
//---------------------------------------------------------
int main(int argc, char* argv[])
{
    if(argc != 2)
    {
        cerr << "Usage: ./overlap_graph <min_overlap>\n";
        return 1;
    }

    int MIN_OVERLAP = stoi(argv[1]);

    vector<string> reads;

    ifstream fin("/home/jahar/data/reads.txt");

    string s;

    while(getline(fin, s))
    {
        if(!s.empty())
            reads.push_back(s);
    }

    fin.close();

    int n = reads.size();

    cout << "Loaded " << n << " reads\n";

    //-----------------------------------------------------
    // Build overlap graph
    //-----------------------------------------------------

    vector<vector<pair<int,int>>> graph(n);

    #pragma omp parallel for schedule(dynamic)
    for(int u = 0; u < n; u++)
    {
        // if(u % 100 == 0)
        //     {
        //         #pragma omp critical
        //         {
        //             cout << "Processed "
        //                 << u
        //                 << "/"
        //                 << n
        //                 << endl;
        //         }
        //     }

        for(int v = 0; v < n; v++)
        {
            if(u == v)
                continue;

            string temp = reads[v] + "$" + reads[u];

            int overlap =
                compute_z(temp, reads[v].length());

            if(overlap >= MIN_OVERLAP)
            {
                graph[u].push_back({v, overlap});
            }
            else{
              graph[u].push_back({v, 0});
            }
        }
    }

    cout << "Graph construction complete.\n";

    //-----------------------------------------------------
    // Save adjacency list
    //-----------------------------------------------------

    ofstream fout("/home/jahar/data/adjacency_list.txt");

    for(int i = 0; i < n; i++)
    {
        fout << i;

        for(auto edge : graph[i])
        {
            fout << " "
                 << edge.first
                 << " "
                 << edge.second;
        }

        fout << "\n";
    }

    fout.close();

    cout << "Adjacency list written to /home/jahar/data/adjacency_list.txt\n";

    return 0;
}
