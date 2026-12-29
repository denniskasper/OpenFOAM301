// Copyright (C) 2026 Dennis Kasper
// SPDX-License-Identifier: GPL-3.0-or-later

// Matrix with one block of 5x5 numbers for each pair of neighbour cells
//
// The five unknowns of a cell are the velocity (3), the pressure and nuTilda. Two triangles L and U
// replace the matrix, so that L*U*x = b can be solved directly, one cell after the other.
//
// The exact L and U have many more entries than the matrix. Here, an entry is only kept if it is close
// to the matrix (incomplete LU). An entry of the matrix has level 0. A new entry (row, column) that comes
// from (row, k) and (k, column) has the level of both together plus 1. Only levels up to "fill" are kept.

class CoupledMatrix
{
public:

    static const label size = 5;
    typedef FixedList<scalar, 25> Block;    // entry (i, j) has the number 5*i + j
    typedef FixedList<scalar, 5> Values;    // the unknowns of one cell

private:

    // The blocks of row i are start_[i] to start_[i + 1] - 1, sorted by the column. diag_[i] is the diagonal
    labelList start_, column_, diag_;
    List<Block> blocks_;

    // a -= b*c
    static void subtractProduct(Block& a, const Block& b, const Block& c)
    {
        for (label i = 0; i < size; i++)
        {
            for (label k = 0; k < size; k++)
            {
                for (label j = 0; j < size; j++)
                {
                    a[size*i + j] -= b[size*i + k]*c[size*k + j];
                }
            }
        }
    }

    // x -= a*y
    static void subtractProduct(Values& x, const Block& a, const Values& y)
    {
        for (label i = 0; i < size; i++)
        {
            for (label j = 0; j < size; j++)
            {
                x[i] -= a[size*i + j]*y[j];
            }
        }
    }

    // Replace a block by its negative inverse (Gauss-Jordan, with exchange of rows)
    static void invertNegative(Block& block)
    {
        Block a(block);
        block = 0.0;
        for (label i = 0; i < size; i++)
        {
            block[size*i + i] = -1.0;
        }

        for (label k = 0; k < size; k++)
        {
            label pivot = k;
            for (label i = k + 1; i < size; i++)
            {
                if (mag(a[size*i + k]) > mag(a[size*pivot + k]))
                {
                    pivot = i;
                }
            }
            const scalar divide = a[size*pivot + k];
            if (mag(divide) < vSmall)
            {
                FatalErrorInFunction << "A block on the diagonal has no inverse" << abort(FatalError);
            }
            for (label j = 0; j < size; j++)
            {
                Swap(a[size*k + j], a[size*pivot + j]);
                Swap(block[size*k + j], block[size*pivot + j]);
                a[size*k + j] /= divide;
                block[size*k + j] /= divide;
            }
            for (label i = 0; i < size; i++)
            {
                const scalar factor = a[size*i + k];
                if (i != k)
                {
                    for (label j = 0; j < size; j++)
                    {
                        a[size*i + j] -= factor*a[size*k + j];
                        block[size*i + j] -= factor*block[size*k + j];
                    }
                }
            }
        }
    }


public:

    // All blocks are zero. Find out which ones are needed
    CoupledMatrix(const fvMesh& mesh, const label fill)
    :
        start_(mesh.nCells() + 1, 0),
        diag_(mesh.nCells())
    {
        const labelListList& neighbours = mesh.cellCells();
        List<labelList> columns(mesh.nCells()), levels(mesh.nCells());

        forAll(neighbours, i)
        {
            std::map<label, label> row;     // column and level
            row[i] = 0;
            forAll(neighbours[i], j)
            {
                row[neighbours[i][j]] = 0;
            }

            // The elimination of the entry (i, k) adds the entries of row k. The list grows inside the loop
            for (auto entry = row.begin(); entry->first < i; ++entry)
            {
                const label k = entry->first;
                forAll(columns[k], j)
                {
                    const label level = entry->second + levels[k][j] + 1;
                    if (columns[k][j] > k && level <= fill)
                    {
                        const auto place = row.insert({columns[k][j], level}).first;
                        place->second = min(place->second, level);
                    }
                }
            }

            for (const auto& entry : row)
            {
                if (entry.first == i)
                {
                    diag_[i] = start_[i] + columns[i].size();
                }
                columns[i].append(entry.first);
                levels[i].append(entry.second);
            }
            start_[i + 1] = start_[i] + columns[i].size();
        }

        column_.setSize(start_[mesh.nCells()]);
        blocks_.setSize(column_.size());
        forAll(columns, i)
        {
            forAll(columns[i], j)
            {
                column_[start_[i] + j] = columns[i][j];
                blocks_[start_[i] + j] = 0.0;
            }
        }
    }

    // Block of two neighbour cells, or of one cell and itself
    Block& operator()(const label row, const label column)
    {
        label i = start_[row];
        while (column_[i] != column)
        {
            i++;
        }
        return blocks_[i];
    }

    scalar blocksPerCell() const
    {
        return scalar(blocks_.size())/diag_.size();
    }

    // Replace the matrix by L (left of the diagonal), U (right of it) and the negative inverse of the diagonal
    void split()
    {
        labelList place(diag_.size(), -1);  // of the columns in the current row

        forAll(diag_, i)
        {
            for (label a = start_[i]; a < start_[i + 1]; a++)
            {
                place[column_[a]] = a;
            }
            for (label a = start_[i]; a < diag_[i]; a++)
            {
                const label k = column_[a];
                const Block entry(blocks_[a]);
                blocks_[a] = 0.0;
                subtractProduct(blocks_[a], entry, blocks_[diag_[k]]);

                for (label b = diag_[k] + 1; b < start_[k + 1]; b++)
                {
                    if (place[column_[b]] != -1)
                    {
                        subtractProduct(blocks_[place[column_[b]]], blocks_[a], blocks_[b]);
                    }
                }
            }
            invertNegative(blocks_[diag_[i]]);
            for (label a = start_[i]; a < start_[i + 1]; a++)
            {
                place[column_[a]] = -1;
            }
        }
    }

    // Solve L*U*x = b. x is b at the beginning
    void solve(List<Values>& x) const
    {
        forAll(x, i)
        {
            for (label a = start_[i]; a < diag_[i]; a++)
            {
                subtractProduct(x[i], blocks_[a], x[column_[a]]);
            }
        }
        forAllReverse(x, i)
        {
            for (label a = diag_[i] + 1; a < start_[i + 1]; a++)
            {
                subtractProduct(x[i], blocks_[a], x[column_[a]]);
            }
            const Values rest(x[i]);
            x[i] = 0.0;
            subtractProduct(x[i], blocks_[diag_[i]], rest);
        }
    }
};
