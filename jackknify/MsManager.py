from contextlib import closing, contextmanager
import shutil
import numpy as np
import os
import astropy.constants as const
import casatools

# The class for handling ms files
class MSmanager:
    def __init__(   self, 
                    filename_in,
                    filename_out,
                    outdir,
                    spws, 
                    fields,
                    data_col="data",
                ):
      
        self.ms_file  = filename_in
        self.ms_save  = filename_out
        self.spws     = spws
        self.fields   = fields
        self.data_col = data_col

        self.ms_copydir = outdir
        self.ms_modelfile = self.ms_copydir + self.ms_file.split('/')[-1]
        
        if not os.path.exists(self.ms_copydir):
            os.makedirs(self.ms_copydir)
        
    @contextmanager
    def _selection(self, field, ddid, writable=False):
        with closing(casatools.ms()) as ms:
            path = self.ms_modelfile if writable else self.ms_file
            ms.open(path, nomodify=not writable)
            if (not ms.selectinit(datadescid=int(ddid))
                    or not ms.select({'field_id': int(field)})
                    or not ms.nrow(selected=True)):
                raise ValueError(f"No data for field {field} and data description {ddid}")
            yield ms

    def uvdata_loader(self):

        UVreal = np.empty(0)
        UVimag = np.empty(0)
        uvdist = np.empty(0)
        uvwghts = np.empty(0)
        us = np.empty(0)
        vs = np.empty(0)
        rows = np.empty(0, dtype=int) # ms row (baseline and time) of each visibility
        nrows = 0

        
        for f, field in enumerate(self.fields):
            for ddid in self.spws[f]:
                with self._selection(field, ddid) as ms:
                    rec = ms.getdata(['u', 'v', self.data_col, 'weight'])
                    freqs = ms.range('chan_freq')['chan_freq'][:,0]
                if self.data_col not in rec:
                    raise ValueError(f"Missing visibility column {self.data_col}")
                data = rec[self.data_col]
                uvreal = (data[0].real + data[1].real) / 2.0
                uvimag = (data[0].imag + data[1].imag) / 2.0
                uvwght = 4.0/(1.0/rec['weight'][0]+1.0/rec['weight'][1])

                u = rec['u']
                v = rec['v']
                uwave  = (u.reshape(-1,1)*freqs/const.c.value)
                vwave  = (v.reshape(-1,1)*freqs/const.c.value)
                
                uwave  = np.swapaxes(uwave, 0, 1)
                vwave  = np.swapaxes(vwave, 0, 1)
                shapes  = np.ones_like(uwave)

                uwave  = uwave.flatten()
                vwave  = vwave.flatten()
                                
                uvwght = (shapes*uvwght.reshape(1,-1)).flatten()

                uvdist  = np.append(uvdist, (uwave**2 + vwave**2)**0.5*1e-3)
                UVreal  = np.append(UVreal,  uvreal)
                UVimag  = np.append(UVimag,  uvimag)
                uvwghts = np.append(uvwghts, uvwght)
                us      = np.append(us, uwave) 
                vs      = np.append(vs, vwave)
                rows    = np.append(rows, np.tile(np.arange(len(u)), len(freqs)) + nrows)
                nrows  += len(u)
    
        return uvdist, UVreal, UVimag, uvwghts, us, vs, rows
    
    def model_to_ms(self, model, sigma = None):
        
        shutil.copytree(self.ms_file, self.ms_modelfile)
    
        index = 0
        for f, field in enumerate(self.fields):
            for ddid in self.spws[f]:
                with self._selection(field, ddid, writable=True) as ms:
                    rec = ms.getdata(['data', 'weight'])
                    shape = rec['data'].shape[1:]
                    count = np.prod(shape)
                    values = model[index:index+count].reshape(shape)
                    rec['data'] = np.array([values, values])

                    if sigma is not None:
                        self.wgts = np.zeros_like(rec['weight']) + 1/sigma**2
                        rec['weight'] = self.wgts

                    if not ms.putdata(rec):
                        raise RuntimeError(f"Failed to write {self.ms_modelfile}")
                    index += count

        os.rename(self.ms_modelfile, self.ms_copydir + self.ms_save.split('/')[-1])
