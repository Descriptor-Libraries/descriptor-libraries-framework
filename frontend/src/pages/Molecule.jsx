import Graph from "../components/Graph"
import React, { useEffect, useState } from 'react';
import { useParams } from "react-router-dom";
import { Box, Grid, Container, TextField, MenuItem, Card, CardContent, Select, InputLabel, FormControl } from "@mui/material";
import Typography from '@mui/material/Typography';
import Button from '@mui/material/Button';
import { CircularProgress } from "@mui/material";
import { retrieveSVG } from "../common/MoleculeUtils";
import { NGLStage, Component } from "../components/NGL"

import MoleculeDataTable from "../components/MoleculeDataTable";

import ReactivityTable from "../components/ReactivityTable";

import { neighborPage, fetchPcaNeighbors, pcaComponentNames, libraryHasFeature } from "../common/MoleculeUtils";

const MoleculeCard = ({ molData, identifierData }) => {
   // Merging molData and identifierData objects and removing 'conformers_id'
  const combinedData = {
   ...molData,
   ...identifierData,
 };
 delete combinedData.conformers_id; // Removing the 'conformers_id' key

 // Function to format keys to title case
 const toTitleCase = (str) => {
   return str.replace(/_/g, ' ').replace(/\w\S*/g, (txt) => {
     return txt.charAt(0).toUpperCase() + txt.substr(1).toLowerCase();
   });
 };

 // Conditionally formatting values (e.g., for molecular_weight)
 const formattedValue = (key, value) => {
   if (key === 'molecular_weight') {
     return value.toFixed(2);
   }
   return value;
 };

 return (
   <div>
     {Object.entries(combinedData)
       .filter(([key, value]) => value != null && value !== '') // Filtering out null or empty values
       .map(([key, value]) => (
       <Typography key={key} align='left'>
         <strong>{toTitleCase(key)}:</strong> {formattedValue(key, value)}
       </Typography>
     ))}
   </div>
 );
};

async function molecule(molecule_id, signal) {
   /**
    * Requests general umap or pca data from the backend.
    * @param {number} molecule_id Id of the molecule to search on.
    * @param {AbortSignal} signal Abortsignal object.
    */
      const response =  await fetch(`/api/${document.location.pathname.split('/')[1]}/molecules/${molecule_id}`, {signal: signal})
   
      if (!response.ok) {
         throw new Error('Invalid Molecule Id')
      }
   
      else {
         return await response.json()
      }
}

async function dimensionality(molecule_id, type, components, signal, limit = 10) {
   /**
    * Requests general UMAP or PCA data from the backend.
    * @param {number} molecule_id Id of the molecule to search on.
    * @param {string} type Type of dimensionality reduction. Can be one of PCA or UMAP.
    * @param {string} components String of comma-separated integers.
    * @param {AbortSignal} signal AbortSignal object.
    * @param {number} limit Limit of the search.
    * @return {json|null} The response JSON or null if there is no UMAP.
    */
   let encoded = encodeURIComponent(components);

   try {
      const response = await fetch(
         `/api/${document.location.pathname.split('/')[1]}/molecules/${molecule_id}/neighbors/?type=${type}&components=${encoded}&skip=0&limit=${limit}`,
         { signal: signal }
      );

      if (!response.ok) {
         // If the status code is 500 (or another specific error), handle gracefully
         if (response.status === 500) {
            console.warn('No data available');
            return null; 
         }
         throw new Error('Invalid Molecule Id or other response error');
      }

      return await response.json();
   } catch (error) {
      console.error('Error in dimensionality function:', error);
      throw error; // Re-throw if needed, or handle in a specific way
   }
}


async function pcaNeighbors(molecule_id, signal, limit = 10) {
   /**
    * Requests the PCA neighbors of a molecule. The components are the library's
    * "neighbor_components" setting, or the backend's choice when there is none.
    * @param {number} molecule_id Id of the molecule to search on.
    * @param {AbortSignal} signal AbortSignal object.
    * @param {number} limit Limit of the search.
    * @return {json|null} The response JSON or null if there is no PCA.
    */
   const response = await fetchPcaNeighbors(molecule_id, limit, 0, signal);

   if (!response.ok) {
      if (response.status === 500) {
         console.warn('No data available');
         return null;
      }
      throw new Error('Invalid Molecule Id or other response error');
   }

   return await response.json();
}


async function identifiers(smiles, signal) {
   /**
    * Requests general umap or pca data from the backend.
    * @param {string} smiles Smiles of the molecule.
    * @param {AbortSignal} signal Abortsignal object.
    * @return {json}  The response json.
    */
      let encoded = encodeURIComponent(smiles);

      const response =  await fetch(`/api/${document.location.pathname.split('/')[1]}/molecules/identifiers/?smiles=${encoded}`, {signal: signal})
   
      if (!response.ok) {
         throw new Error('Invalid Molecule Smiles')
      }
   
      else {
         return await response.json()
      }
}

export default function MoleculeInfo() {
   const params = useParams();
   const [ molData, setMolData ] = useState([]);
   const [ umapNeighborData, setUmapNeighborData ] = useState([]);
   const [ pcaNeighborData, setPcaNeighborData ] = useState([]);
   const [ identifierData, setIdentifierData ] = useState([]);
   const [ neighborData, setNeighborData ] = useState([]);
   const [ components, setComponents ] = useState(["1", "2"]);
   const [ pcaComponents, setPcaComponents ] = useState(["1", "2"]);
   const [ type, setType ] = useState("pca");
   const [ svg, setSvg ] = useState({});
   const [ allConformers, setAllConformers ] = useState([]);
   const [ conformer, setConformer ] = useState("");
   const [ conformerCluster, setConformerCluster ] = useState([]);
   const [ width, setWidth ] = useState(window.innerWidth);
   const [ hasReactivity, setHasReactivity ] = useState(false);

   useEffect(() => {
      libraryHasFeature("reactivity_ratio").then(setHasReactivity);
   }, []);

   useEffect(() => {
    function checkMobile() {
      setWidth(window.innerWidth);
    }

    // Set isMobile at the start in case it's not the initial render
    checkMobile();

    window.addEventListener('resize', checkMobile);

    // Cleanup the listener when the component is unmounted
    return () => window.removeEventListener('resize', checkMobile);
  }, []); // Empty array means this effect runs once on mount and cleanup on unmount

   function switchDimensionality(event) {
      setType(event.target.value);
      if (event.target.value === "umap")
      {
         setComponents(["1", "2"]);
         setNeighborData(umapNeighborData);
      }
      else {
         setComponents(pcaComponents);
         setNeighborData(pcaNeighborData);
      }
   }

   function loadData(signal, molid) {
      /**
       * Main driver function which loads the neighbors for a molecule requested by the user.
       * @param {AbortSignal} signal Abortsignal object.
       */
         const fetchData = async () => {
            const molecule_data = await molecule(molid, signal);
            const umap_neighbor_data = await dimensionality(molid, "umap", ["1", "2"], signal);
            const pca_neighbor_data = await pcaNeighbors(molid, signal);
            const pca_component_names = await pcaComponentNames(pca_neighbor_data);
            const svg_data = await retrieveSVG(molecule_data.smiles, signal);
            const identifier_data = await identifiers(molecule_data.smiles, signal);
            return [ molecule_data, umap_neighbor_data, pca_neighbor_data, svg_data, identifier_data, pca_component_names ]
         }

         fetchData()
         .catch( (error) => {
            console.log(error);
         })
         .then( (items )=> {
            setMolData(items[0]);
            // A library without UMAP (or PCA) coordinates gives null here.
            setUmapNeighborData(items[1] || []);
            setPcaNeighborData(items[2] || []);
            setSvg(items[3]);
            setIdentifierData(items[4][0]);
            // Initial set neighbor data to pca so it appears on load.
            setNeighborData(items[2] || []);
            setPcaComponents(items[5]);
            setComponents(items[5]);
            // If we have conformers, we can set our states.
            if (items[0].conformers_id.length > 0)
            {
               // Get list of conformers
               setAllConformers(items[0].conformers_id);
               // Set conformer to the first one available.
               setConformer(items[0].conformers_id[0].toString());
            }
      })
   }
   
   // initial load of data
   // and load when search changes. 
   useEffect( ( ) => {
      const controller = new AbortController();
      const signal = controller.signal;

      // setUpdatedParameters(false);
      loadData(signal, params.molid);

      return () => {
      controller.abort();
      }
   },
      // eslint-disable-next-line react-hooks/exhaustive-deps
      [ params ]
   );

   useEffect(() => {
      const controller = new AbortController();
      const signal = controller.signal;
      fetch(`/api/${document.location.pathname.split('/')[1]}/conformers/data/` + conformer, {signal: signal})
      .then(response => response.json())
      .then(data => {
         if (data.cluster) { 
             setConformerCluster(data.cluster);
         } else {
             setConformerCluster(false); 
         }
      })
      
   }, [conformer]);
  

   return (
      <Container maxWidth="xl">
         <Grid container alignItems="center" justifyContent="center" spacing={2}>
            <Grid item xs={(width > 1366) ? 6 : 12} sx={{mt: 3}}>
            {Object.keys(svg).length > 0 && 
               <Box 
                  display="flex"
                  justifyContent="center"
                  alignItems="center" 
                  width="100%">
                     <img alt='' src={`data:image/svg+xml;utf8,${encodeURIComponent(svg.svg)}`} />
               </Box>}
                  {Object.keys(molData).length > 0 && 
                        <Card>
                           <CardContent>
                            <MoleculeCard molData={molData} identifierData={identifierData} />
                           <Box display="flex" justifyContent="center">
                              <Button variant="contained" sx={{ m: 0.5 }} onClick={() => neighborPage(params.molid)}>View Molecule Neighbors</Button>
                           </Box>
                           </CardContent>
                        </Card>}
            </Grid>
            <Grid item xs={(width > 1366) ? 6 : 12}>
               {Object.keys(molData).length > 0 && <MoleculeDataTable molecule_id={molData.molecule_id} initial_data_type="ml" />}
            </Grid>
            {(width > 768) && allConformers.length > 0 && conformer.length > 0 && <Grid item xs={(width > 1366) ? 6 : 12}>
               <Container>
                  <FormControl fullWidth variant="standard">
                     <InputLabel id="conformer">{allConformers.length} Conformers</InputLabel>
                     <Select
                     labelId="conformer"
                     id="dimension-outline"
                     value={conformer}
                     style={{width: 125}}
                     MenuProps={{ PaperProps: { sx: { maxHeight: 200 } } }}
                     onChange={ function(event) {setConformer(event.target.value.toString());} }
                     >
                        {allConformers.map((item, index) => (
                           <MenuItem key={index} value={item}>{index+1}</MenuItem>
                        ))}
                     </Select>
                  </FormControl>
                  <Typography variant="caption" align="center" style={{ visibility: conformerCluster ? 'visible' : 'hidden' }}>
                     This conformer ensemble was clustered.
                  </Typography>
                     <Box display="flex" justifyContent="center" alignItems="center">
                     <NGLStage width="700px" height="600px" >
                        <Component path={`/api/${document.location.pathname.split('/')[1]}/conformers/export/`+ conformer + ".sdf"} />
                     </NGLStage>
                  </Box>
               </Container>
            </Grid>}
            {(width > 768) && <Grid item xs={(width > 1366) && allConformers.length > 0 && conformer.length > 0 ? 6 : 12}>
               {Object.keys(neighborData).length > 0 ? 
               <Box display="flex" flexDirection="column" justifyContent="center" alignItems="center">
                  <TextField
                  select
                  id="dimension-outline"
                  value={type}
                  onChange={event => switchDimensionality(event)}
                  sx={{ mb: 1 }}
                  >
                        {umapNeighborData.length > 0 && <MenuItem value={"umap"}>UMAP</MenuItem>}
                        <MenuItem value={"pca"}>PCA</MenuItem>
                  </TextField>
                  <Container sx={{ display: 'flex', height: 600, mb: 10}}>
                     <Graph molData={neighborData} componentArray={components} type={type} neighborSearch={true}></Graph>
                  </Container>
               </Box>
               :
               <Box display="flex" flexDirection="column" justifyContent="center" alignItems="center">
                  <CircularProgress />
               </Box>
               }
            </Grid>
            }
            {Object.keys(molData).length > 0 && (width > 768) && <Grid item xs={12}>
            </Grid>}
            {hasReactivity && Object.keys(molData).length > 0 && <Grid item xs={12}>
               <ReactivityTable molecule_id={molData.molecule_id} />
            </Grid>}
         </Grid>
      </Container>
   )
}
