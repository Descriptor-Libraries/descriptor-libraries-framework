import React, { useEffect, useState } from 'react';

import { DataGrid } from "@mui/x-data-grid";
import { Box, Button, Link, Paper, TextField, Typography } from "@mui/material";
import DownloadIcon from '@mui/icons-material/Download';

const library = () => document.location.pathname.split('/')[1];

const byName = (x, y) => String(x).localeCompare(String(y), undefined, { numeric: true });

const ratio = ({ value }) => (value === null || value === undefined ? "" : value.toPrecision(3));
const logRatio = ({ value }) => (value === null || value === undefined ? "" : value.toFixed(3));

const ReactivityTable = ({ molecule_id }) => {
    /**
     * Reactivity ratios of one molecule (A) with every partner (B), both directions,
     * as a sortable table with the partners' structures and a CSV download.
     * @param {number|string} molecule_id Id of molecule A.
     */
    const [rows, setRows] = useState(null);
    const [search, setSearch] = useState("");

    useEffect(() => {
        const controller = new AbortController();
        setRows(null);
        fetch(`/api/${library()}/reactivity/molecule/${encodeURIComponent(molecule_id)}`, { signal: controller.signal })
            .then(response => {
                if (!response.ok) {
                    throw new Error('Network response was not ok');
                }
                return response.json();
            })
            .then(data => setRows(data))
            .catch(error => {
                if (error.name !== 'AbortError') {
                    console.error('Error fetching reactivity ratios:', error);
                    setRows([]);
                }
            });
        return () => controller.abort();
    }, [molecule_id]);

    const columns = [
        {
            field: 'smiles', headerName: 'Structure', width: 130, sortable: false, filterable: false,
            renderCell: params => (
                <img
                    src={`/depict/cow/svg?smi=${encodeURIComponent(params.value)}&w=30&h=24`}
                    alt={`Structure of ${params.row.molecule_id}`}
                    loading="lazy"
                    style={{ width: 120, height: 96 }}
                />
            ),
        },
        {
            field: 'molecule_id', headerName: 'Molecule B', width: 130, sortComparator: byName,
            renderCell: params => (
                <Link href={`/${library()}/molecule/${params.value}`} target="_blank" rel="noreferrer">{params.value}</Link>
            ),
        },
        { field: 'r12', headerName: 'r AB', type: 'number', width: 110, valueFormatter: ratio },
        { field: 'r21', headerName: 'r BA', type: 'number', width: 110, valueFormatter: ratio },
        { field: 'ln_r12', headerName: 'ln r AB', type: 'number', width: 110, valueFormatter: logRatio },
        { field: 'ln_r21', headerName: 'ln r BA', type: 'number', width: 110, valueFormatter: logRatio },
    ];

    const wanted = search.trim().toLowerCase();
    const shown = (rows || []).filter(row => String(row.molecule_id).toLowerCase().includes(wanted));

    return (
        <Paper elevation={3} sx={{ p: 2, mb: 4 }}>
            <Box sx={{ display: 'flex', alignItems: 'center', gap: 2, flexWrap: 'wrap', mb: 1 }}>
                <Typography variant="h6">Reactivity ratios</Typography>
                <Typography color="text.secondary" sx={{ flexGrow: 1 }}>
                    A is {molecule_id}; B is the molecule in each row.
                </Typography>
                <TextField size="small" label="Find molecule B" value={search} onChange={event => setSearch(event.target.value)} />
                <Button
                    startIcon={<DownloadIcon />}
                    disabled={!rows || rows.length === 0}
                    href={`/api/${library()}/reactivity/export/${encodeURIComponent(molecule_id)}`}
                >
                    Download CSV
                </Button>
            </Box>
            <Box sx={{ height: 640, width: '100%' }}>
                <DataGrid
                    rows={shown}
                    columns={columns}
                    getRowId={row => row.molecule_id}
                    loading={rows === null}
                    rowHeight={100}
                    disableRowSelectionOnClick
                    initialState={{
                        pagination: { paginationModel: { pageSize: 25 } },
                        sorting: { sortModel: [{ field: 'r12', sort: 'desc' }] },
                    }}
                    pageSizeOptions={[10, 25, 50, 100]}
                    localeText={{ noRowsLabel: rows && rows.length > 0 ? "No molecule with that name" : "No reactivity ratios for this molecule" }}
                />
            </Box>
        </Paper>
    );
};

export default ReactivityTable;
