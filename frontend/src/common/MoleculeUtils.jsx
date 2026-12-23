import React from 'react';
import { styled } from '@mui/material/styles';
import { Typography } from "@mui/material";
import Paper from '@mui/material/Paper';
import Grid from '@mui/material/Grid';
import Container from '@mui/material/Container';
import Button from '@mui/material/Button';

const Item = styled(Paper)(({ theme }) => ({
    backgroundColor: theme.palette.mode === 'dark' ? '#1A2027' : '#fff',
    ...theme.typography.body2,
    padding: theme.spacing(1),
    textAlign: 'center',
    color: theme.palette.text.secondary,
  }));

async function substructureSearch(substructure, limit=48, skip=0, signal) {
    let encoded = encodeURIComponent(substructure);
    
    const response =  await fetch(`/api/${document.location.pathname.split('/')[1]}/molecules/search/?substructure=${encoded}&skip=${skip}&limit=${limit}`, {signal: signal})

    if (!response.ok) {
        throw new Error('Invalid SMILES')
    }

    else {
        return await response.json()
    }
}

// Read once per page load and feature; see libraryHasFeature().
const featurePromises = {};

function libraryHasFeature(feature) {
  /**
   * Whether an optional feature is switched on for this library: it must be listed under
   * "features" in brand/names.json and the backend must report it too (it has the data).
   * @param {string} feature Name of the feature, for example "reactivity_ratio".
   * @return {Promise<boolean>}
   */
  if (!featurePromises[feature]) {
    const library = document.location.pathname.split('/')[1];
    featurePromises[feature] = fetch(`/${library}/brand/names.json`)
      .then(response => response.json())
      .then(data => {
        if (!data?.[0]?.features?.includes(feature)) {
          return false;
        }
        return fetch(`/api/${library}/features`)
          .then(response => (response.ok ? response.json() : {}))
          .then(answer => answer.features?.includes(feature) ?? false);
      })
      .catch(() => false);
  }
  return featurePromises[feature];
}

// Read once per page load; see reactivityNoteSetting().
let reactivityNotePromise;

function reactivityNoteSetting() {
  /**
   * The library's own note on its predicted reactivity ratios (what the model is meant for,
   * its limits): the optional "reactivity_note" key in brand/names.json. It is shown in place
   * of the general remark that the values are predictions.
   * @return {Promise<string>} The note, or "" when the library has none.
   */
  if (!reactivityNotePromise) {
    reactivityNotePromise = fetch(`/${document.location.pathname.split('/')[1]}/brand/names.json`)
      .then(response => response.json())
      .then(data => {
        const value = data && data[0] && data[0].reactivity_note;
        return typeof value === 'string' ? value.trim() : '';
      })
      .catch(() => '');
  }
  return reactivityNotePromise;
}

// Read once per page load; see neighborComponentsSetting().
let neighborComponentsPromise;

function neighborComponentsSetting() {
  /**
   * The library's own choice of principal components for the neighbor search: the optional
   * "neighbor_components" key in brand/names.json, for example "1,2".
   * @return {Promise<string|null>} The setting, or null when the library leaves the choice to the backend.
   */
  if (!neighborComponentsPromise) {
    neighborComponentsPromise = fetch(`/${document.location.pathname.split('/')[1]}/brand/names.json`)
      .then(response => response.json())
      .then(data => {
        const value = data && data[0] && data[0].neighbor_components;
        const cleaned = typeof value === 'string' ? value.replace(/\s/g, '') : '';
        return /^\d+(,\d+)*$/.test(cleaned) ? cleaned : null;
      })
      .catch(() => null);
  }
  return neighborComponentsPromise;
}

async function fetchPcaNeighbors(molecule_id, limit, skip, signal) {
  /**
   * Requests the PCA neighbors of a molecule.
   * Which components are used: the library's "neighbor_components" setting if it has one;
   * otherwise the backend decides (the first three, or two if the library only has two).
   * @param {number|string} molecule_id Id of the molecule to query.
   * @param {number} limit Limit of the search.
   * @param {number} skip How many values to skip.
   * @param {AbortSignal} signal Abortsignal object.
   * @return {Response} The fetch response.
   */
  const setting = await neighborComponentsSetting();
  const url = `/api/${document.location.pathname.split('/')[1]}/molecules/${molecule_id}/neighbors/?type=pca&skip=${skip}&limit=${limit}`;

  if (setting) {
    return fetch(`${url}&components=${encodeURIComponent(setting)}`, {signal: signal});
  }

  let response = await fetch(url, {signal: signal});
  if (response.status === 400) {
    // Backends from before the automatic choice always ask for three components and
    // reject libraries that have two. Ask for two explicitly.
    response = await fetch(`${url}&components=${encodeURIComponent("1,2")}`, {signal: signal});
  }
  return response;
}

async function pcaComponentNames(molData) {
  /**
   * Names of the components a PCA neighbor result holds, for axis labels: ["1", "2", "3"].
   * @param {Array} molData Result of fetchPcaNeighbors.
   * @return {Array<string>} One name per component.
   */
  const setting = await neighborComponentsSetting();
  const count = molData && molData[0] && molData[0].components ? molData[0].components.length : 2;
  if (setting) {
    // The backend returns the components in ascending order.
    const names = setting.split(',').sort((a, b) => a - b);
    if (names.length === count) {
      return names;
    }
  }
  return Array.from({ length: count }, (_, index) => String(index + 1));
}

function moleculePage(molecule_id) {
  /**
   * Redirects to the molecule page for the molecule on click.
   * @param {molecule_id} number molecule id for the molecule.
   */
  // Gets the original url for the window and splits it into its components. The first element will always be http(s):, second will always be empty, third will always be 
  // website name. Need the first and third elements (0, 2) to redirect to the molecule endpoint below. This is so that regardless of which page we are on, we can redirect to the
  // molecule page.
  let og_url = window.location.href.split("/");
  let url = og_url[0] + "//" + og_url[2] + `/${document.location.pathname.split('/')[1]}/molecule/` + molecule_id;
  window.open(url, "_blank", "noreferrer");
}

function neighborPage(molecule_id) {
  /**
   * Redirects to the molecule page for the molecule neighbor search on click.
   * @param {molecule_id} number molecule id for the molecule.
   */
  // Gets the original url for the window and splits it into its components. The first element will always be http(s):, second will always be empty, third will always be 
  // website name. Need the first and third elements (0, 2) to redirect to the neighboar endpoint below. 
  let og_url = window.location.href.split("/");
  let url = og_url[0] + "//" + og_url[2] + `/${document.location.pathname.split('/')[1]}/neighbors/` + molecule_id;
  window.open(url, "_blank", "noreferrer");
}


function dynamicGrid( svgs ) {
    /**
     * Generates a Grid filled with the svgs for the molecules.
     * @param {json} svgs Json containing the svg, smiles, and distance for each neighbor.
     * @return {jsx} The front end JSX that will generate the HTML users will interact with. It is a grid of items (described above) filled with the 
     * svg, smiles and distance of the molecule.
     */
    return (
        <Container>
        <Grid container spacing={2} sx= {{ mt: 6 }}>
        {
        svgs.map((result) => (
        <Grid item xs={12} md={4}>
            {result.distance == 0 ? 
            // True condition - render Item with border if distance is 0.
            <Item sx={{border: 3, borderColor: '#ed1c24'}}>
            <img alt='' src={`data:image/svg+xml;utf8,${encodeURIComponent(result.svg)}`} />
            <Typography sx={{ wordBreak: "break-word" }}> <strong>SMILES: </strong> { result.smiles }</Typography>
            <Button variant="contained" sx={{ m: 0.5 }} onClick={() => moleculePage(result.molecule_id)}>
              <span style={{ textTransform: 'capitalize', fontSize: '16px' }}>
                View Details
              </span>
            </Button>
            </Item>
            // False condition - render Item without border if distance is not 0.
            :
            <Item>
            <img alt='' src={`data:image/svg+xml;utf8,${encodeURIComponent(result.svg)}`} />
            <Typography sx={{ wordBreak: "break-word" }}> <strong>SMILES: </strong> { result.smiles }</Typography>
            
            {result.distance !== undefined && (
                <Typography sx={{ wordBreak: "break-word" }}>
                  <strong>Distance: </strong> {result.distance.toFixed(2)}
                </Typography>
              )}
            <Button variant="contained" sx={{ m: 0.5 }} onClick={() => moleculePage(result.molecule_id)}>
              <span style={{ textTransform: 'capitalize', fontSize: '16px' }}>
                View Details
              </span>
            </Button>
            <Button variant="contained" sx={{ m: 0.5 }} onClick={() => neighborPage(result.molecule_id)}>
            <span style={{ textTransform: 'capitalize', fontSize: '16px' }}>
                View Neighbors
            </span>
            </Button>
            </Item>} 
        </Grid>
        ))
        }
        
    </Grid>
    </Container>
    )
  }


async function retrieveSVG(smiles, molecule_id, substructure = undefined, distance = undefined, signal) {
    /**
     * Retrieve SVG representation of a molecule.
     *
     * @param {string} smiles - SMILES representation of the molecule.
     * @param {string} molecule_id - molecule_id for the molecule.
     * @param {string} [substructure=undefined] - SMILES representation of the substructure to highlight (optional).
     * @param {number} [distance=undefined] - Distance between the molecule and a reference molecule (optional).
     * @param {AbortSignal} [signal] - Signal object for aborting the fetch request (optional).
     * @returns {Promise<Object>} - A Promise that resolves to an object containing the SVG, SMILES, and distance (if provided).
     */
    let encoded = encodeURIComponent(smiles);
    let encodedSub = encodeURIComponent(substructure);
  
    const response = await fetch(`/depict/cow/svg?smi=${encoded}&sma=${encodedSub}`, {signal: signal});
  
    const svg = await response.text();
    let result = {}
    result["svg"] = svg;
    result["smiles"] = smiles;
    result["molecule_id"] = molecule_id;
  
    if (typeof distance !== "undefined") {
      result["distance"] = distance;
    }
  
    return result;
  }
  

  async function retrieveAllSVGs(items, substructure = undefined) {
    /**
   * Retrieve SVGs for a list of molecules.
   *
   * @param {Array<Object>} items - An array of objects containing molecule data, including SMILES and distance (if applicable).
   * @param {string} [substructure=undefined] - SMILES representation of the substructure to highlight in all molecules (optional).
   * @returns {Promise<Array<Object>>} - A Promise that resolves to an array of objects containing SVG, SMILES, and distance for each molecule.
   */
    return await Promise.all(items.map((item) => {
      return retrieveSVG(item.smiles, item.molecule_id, substructure, item.dist);
    }));
  }


const downloadMoleculeData = (moleculeIDs, data_type="ml", context=null) => {
  const a = document.createElement('a');
  let search_string = `/api/${document.location.pathname.split('/')[1]}/molecules/data/export/batch?molecule_ids=${moleculeIDs}&data_type=${data_type}`;

  if (context) {
    search_string += `&context=${context}`;
  }

  a.href = search_string;
  a.download = true; 
  a.style.display = 'none';

  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
}
  
const extractIdsFromResults = (svg_results) => {
  return svg_results.map(result => result.molecule_id).join(',');
}
  


export { retrieveSVG, retrieveAllSVGs, dynamicGrid, substructureSearch, neighborPage, downloadMoleculeData, extractIdsFromResults, fetchPcaNeighbors, pcaComponentNames, libraryHasFeature, reactivityNoteSetting };