import React, { useEffect, useState } from 'react';

import { Autocomplete, Box, Button, Container, FormControlLabel, Link, Paper, Switch, TextField, Typography } from "@mui/material";

import { reactivityNoteSetting } from "../common/MoleculeUtils";

const library = () => document.location.pathname.split('/')[1];

function PairMolecule({ label, molecule }) {
    /**
     * One side of the pair: its label, structure and a link to its molecule page.
     * @param {string} label "M1" or "M2".
     * @param {object} molecule Molecule with molecule_id and smiles.
     */
    return (
        <Box sx={{ textAlign: 'center' }}>
            <img
                src={`/depict/cow/svg?smi=${encodeURIComponent(molecule.smiles)}&w=40&h=40`}
                alt={`Structure of ${molecule.molecule_id}`}
                style={{ width: '40mm', height: '40mm' }}
            />
            <Typography>
                {label}:{' '}
                <Link href={`/${library()}/molecule/${molecule.molecule_id}`} target="_blank" rel="noreferrer">
                    {molecule.molecule_id}
                </Link>
            </Typography>
        </Box>
    );
}

function Ratio({ index, r, lnR }) {
    /**
     * One direction of the pair: the predicted ratio, with its natural logarithm underneath.
     * @param {number} index 1 for the ratio of M1 (the pair in the order M1, M2), 2 for that of M2.
     */
    return (
        <Box sx={{ textAlign: 'center' }}>
            <Typography variant="h5">
                predicted_r<sub>{index}</sub> = {r === null ? "not available" : r.toPrecision(3)}
            </Typography>
            {lnR !== null && <Typography color="text.secondary">predicted_ln(r<sub>{index}</sub>) = {lnR.toFixed(3)}</Typography>}
        </Box>
    );
}

const ReactivityPair = ({ molData, active, setActive, pair, setPair }) => {
    /**
     * Picks a pair of molecules and shows their predicted reactivity ratios in both directions.
     * The pair is chosen by clicking two points on the plot (handled by the page, which
     * owns `pair`) or by naming the two molecules here.
     * @param {Array} molData Molecules on the plot, each with molecule_id and smiles.
     * @param {boolean} active Whether picking is switched on.
     * @param {Array} pair The two chosen molecules [M1, M2]; either can be null.
     */
    const [ratios, setRatios] = useState(null);
    const [message, setMessage] = useState("");
    const [note, setNote] = useState("");

    useEffect(() => {
        reactivityNoteSetting().then(setNote);
    }, []);

    const [a, b] = pair;
    // The answer on screen must be the one for the current pair: after a change, `ratios` still holds the previous one until it is cleared.
    const shown = ratios && a && b && ratios.m1 === a.molecule_id && ratios.m2 === b.molecule_id ? ratios : null;
    const options = [...molData].sort((x, y) =>
        String(x.molecule_id).localeCompare(String(y.molecule_id), undefined, { numeric: true }));

    useEffect(() => {
        setRatios(null);
        setMessage("");
        if (!a || !b) {
            return;
        }
        if (a.molecule_id === b.molecule_id) {
            setMessage("Choose two different molecules.");
            return;
        }

        let current = true;
        const query = `m1=${encodeURIComponent(a.molecule_id)}&m2=${encodeURIComponent(b.molecule_id)}`;
        fetch(`/api/${library()}/reactivity/pair?${query}`)
            .then(response => {
                if (response.status === 404) {
                    return null;
                }
                if (!response.ok) {
                    throw new Error('Network response was not ok');
                }
                return response.json();
            })
            .then(data => {
                if (!current) {
                    return;
                }
                if (data === null) {
                    setMessage("No predicted reactivity ratio is available for this pair.");
                } else {
                    setRatios(data);
                }
            })
            .catch(error => {
                console.error('Error fetching reactivity ratios:', error);
                if (current) {
                    setMessage("The predicted reactivity ratios could not be loaded.");
                }
            });

        return () => { current = false; };
    }, [a, b]);

    const picker = (label, value, index) => (
        <Autocomplete
            size="small"
            sx={{ width: 180 }}
            options={options}
            value={value}
            getOptionLabel={option => String(option.molecule_id)}
            isOptionEqualToValue={(option, chosen) => option.molecule_id === chosen.molecule_id}
            onChange={(event, chosen) => setPair(index === 0 ? [chosen, b] : [a, chosen])}
            renderInput={params => <TextField {...params} label={label} />}
        />
    );

    return (
        <Container sx={{ mt: 3 }}>
            <Paper variant="outlined" sx={{ p: 2 }}>
                <Box sx={{ display: 'flex', alignItems: 'center', gap: 2, flexWrap: 'wrap' }}>
                    <FormControlLabel
                        control={<Switch checked={active} onChange={event => setActive(event.target.checked)} />}
                        label="Compare a pair: predicted reactivity ratios"
                    />
                    {active && picker("M1", a, 0)}
                    {active && picker("M2", b, 1)}
                    {active && (a || b) && <Button onClick={() => setPair([null, null])}>Clear</Button>}
                </Box>
                {active && !(a && b) &&
                    <Typography color="text.secondary" sx={{ mt: 1 }}>
                        {a ? "Click a second point on the plot" : "Click two points on the plot"}, or choose the molecules by name.
                    </Typography>
                }
                {active && message && <Typography sx={{ mt: 1 }}>{message}</Typography>}
                {active && shown &&
                    <Box sx={{ display: 'flex', alignItems: 'center', justifyContent: 'center', gap: 4, flexWrap: 'wrap', mt: 1 }}>
                        <PairMolecule label="M1" molecule={a} />
                        <Box>
                            <Ratio index={1} r={shown.r12} lnR={shown.ln_r12} />
                            <Box sx={{ mt: 2 }} />
                            <Ratio index={2} r={shown.r21} lnR={shown.ln_r21} />
                        </Box>
                        <PairMolecule label="M2" molecule={b} />
                    </Box>
                }
                {active &&
                    <Typography variant="body2" color="text.secondary" sx={{ mt: 2 }}>
                        {note || "These are values predicted by a model, not measured values."}
                    </Typography>
                }
                {active &&
                    <Typography variant="body2" color="text.secondary" sx={{ mt: 1 }}>
                        predicted_r<sub>1</sub> is the prediction for the pair in the order (M1, M2), predicted_r<sub>2</sub> for the order (M2, M1).
                    </Typography>
                }
            </Paper>
        </Container>
    );
};

export default ReactivityPair;
