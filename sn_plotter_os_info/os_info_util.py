from . import plt
import pandas as pd
import numpy as np
import glob
from sn_plotter_tools.plot_tools import plot_xy
from sn_plotter_analysis import plt,filtercolors
from sn_tools.sn_obs import season

def plot_summary(data, field='DD:COSMOS',
                 varx='year', labx='year',
                 vary='seq_tot_y', laby='',
                 figtit='DD:COSMOS',
                 df_config=pd.DataFrame(),
                 cumsum=False):
    """
    Summary plot

    Parameters
    ----------
    data : pandas df
        Data to process.
    field : str, optional
        Field type. The default is 'DD:COSMOS'.
    varx : str, optional
        x-axis variable. The default is 'year'.
    labx : str, optional
        x-axis label. The default is 'year'.
    vary : str, optional
        y-axis variable. The default is 'seq_tot_y'.
    laby : str, optional
        y-axis label. The default is ''.
    figtit : str, optional
        Figure title. The default is 'DD:COSMOS'.
    df_config : pandas df, optional
        config for the plot. The default is pd.DataFrame().
    cumsum: bool, optional.
        to plot cumsum. The default is False.

    Returns
    -------
    None.

    """

    fig, ax = plt.subplots(figsize=(16, 8))
    fig.suptitle(figtit)
    fig.subplots_adjust(right=0.75)

    idx = data['target_name'] == field

    sel = data[idx]

    dbNames = sel['dbName'].unique()

    for dbName in dbNames:
        io = sel['dbName'] == dbName
        selb = sel[io]
        idxb = df_config['dbName'] == dbName
        selp = df_config[idxb]
        ls = selp['ls'].values[0]
        marker = selp['marker'].values[0]
        color = selp['color'].values[0]
        dbNameb = selp['dbName_plot'].values[0]

        tp = selb[vary]
        if cumsum:
            tp = np.cumsum(selb[vary])

        ax.plot(selb[varx], tp,
                ls=ls, marker=marker, color=color, mfc='None', label=dbNameb)

    ax.grid(visible=True)
    ax.set_xlabel(r'{}'.format(labx))
    ax.set_ylabel(r'{}'.format(laby))
    if laby == '':
        ax.tick_params(axis='y', labelrotation=20, labelsize=10)

    ax.legend(loc='upper center',
              bbox_to_anchor=(1.20, 0.7),
              ncol=1, fontsize=12, frameon=False)

    # plt.tight_layout()
    return ax

def load_data(dbDir, dbName, fields, fieldType='DD'):
    """
    Function to load the data

    Parameters
    ----------
    dbDir : str
        data main directory.
    dbName : str
        OS to analyze.
    fields : list(str)
        list of fields to process.
    fieldType : str, optional
        type of field (DD/WFD). The default is 'DD'.

    Returns
    -------
    df : pandas df
        output data.

    """

    theDir = '{}/{}'.format(dbDir, dbName)
    prefix = '{}_pixels_{}'.format(fieldType, dbName)
    
    df = pd.DataFrame()
    fName = '{}/{}*.hdf5'.format(theDir, prefix)
    print('search_path',fName)
    fis = glob.glob(fName)
    for fi in fis:
        dd = pd.read_hdf(fi)
        df = pd.concat((df, dd))
    
    return df

def load_sel_dust(dbDir,dbNames,fields,fieldType='DD',
              nside=128,ebvofMW_max=0.25):
    """
    Function to load data and apply E(B-V) selection on pixels

    Parameters
    ----------
    dbDir : str
        Data location dir.
    dbNames : list(str)
        OS to load data from.
    fields : list(str)
        fields to consider.
    fieldType : str, optional
        field type (WFD/DD). The default is 'DD'.
    nside : int, optional
        nside healpix parameter. The default is 128.
    ebvofMW_max : float, optional
        E(B-V) selection value (max). The default is 0.25.

    Returns
    -------
    df : pandas df
        resulting data.

    """
    
    df = pd.DataFrame()
    for dbName in dbNames:
        df_ = load_data(dbDir, dbName, fields, fieldType=fieldType)
        if len(df_) == 0:
            print('probleme here: OS not found',dbName)
            continue
        df_['dbName'] = dbName
        df_['nvisits_gri'] = df_['nvisits_g']+df_['nvisits_r']+df_['nvisits_i']
        df = pd.concat((df,df_))

    #load the dust_map

    fDust = 'reference_files/dustmap_{}_delta_mag_dust.hdf5'.format(nside)
    df_dust = pd.read_hdf(fDust)

    df = df.merge(df_dust,left_on=['healpixID'],right_on=['healpixID'])

    #select on dust

    idx = df['ebvofMW'] < ebvofMW_max
    df = df[idx]

    print('nentries',len(df))
    
    return df

def slices(data,var='pixDec',varb='Dec',
           varsum=['nvisits',
                   'nvisits_u','nvisits_g',
                   'nvisits_r','nvisits_i',
                   'nvisits_z','nvisits_y',
                   'density'], 
           bins=np.arange(-90.,90.,10.)):
    """
    Function to estimate obs var for dec slices(<> 180 deg) 

    Parameters
    ----------
    data : pandas df
        Data to process.
    var : str, optional
        variable for the slices. The default is 'pixDec'.
    varb : str, optional
        output variable. The default is 'Dec'.
    varsum : list(str), optional
        list of columns to consider. The default is ['nvisits','nvisits_u',
                                                     'nvisits_g','nvisits_r',
                                                     'nvisits_i','nvisits_z',
                                                     'nvisits_y','density'].
    bins : array, optional
        bins for slices. The default is np.arange(-90.,90.,10.).

    Returns
    -------
    res : pandas df
        the result.

    """
    
    
    group = data.groupby(pd.cut(data[var], bins),observed=False)
    nvisits_sum = data['nvisits'].sum()
    nvisits_med = data['nvisits'].median()
    nvisits_mean = data['nvisits'].mean()
    
    idx = data['pixDec'] <= 10
    nvisits_min = data[idx]['nvisits'].min()
    
    ref_med = {}
    ref_mean = {}
    for vv in varsum:
        ref_med[vv] = data[vv].median()
        ref_mean[vv] = data[vv].mean()
    
    res = pd.DataFrame()
    
    for name,gr in group:
        dd = {}
        dd['{}_min'.format(varb)] = [float(name.left)]
        dd['{}_max'.format(varb)] = [float(name.right)]
      
        for vv in varsum:
            dd[vv] = [int(gr[vv].sum())]
            #dd[vv] = [grb[vv].mean()]
            dd['{}_std'.format(vv)] = [gr[vv].std()]
            dd['diff_{}'.format(vv)] = [gr[vv].mean()-ref_mean[vv]]
            """
            dd['frac_{}'.format(vv)] = [100.*gr[vv].sum()/nvisits_sum]
            dd['diff_{}'.format(vv)] = [gr[vv].median()-nvisits_med]
            dd['doff_{}'.format(vv)] = [gr[vv].mean()-nvisits_mean]
            #dd['daff_{}'.format(vv)] = [gr[vv].sum()-nvisits_min]
            """
        rr = pd.DataFrame.from_dict(dd)
        
        res = pd.concat((res,rr))
    
    return res

def slices_ra(data,var='pixDec',varb='Dec',
           varsum=['nvisits',
                   'nvisits_u','nvisits_g',
                   'nvisits_r','nvisits_i',
                   'nvisits_z','nvisits_y',
                   'density'], 
           bins=np.arange(-90.,90.,10.)):
    """
    Function to estimate obs var for dec slices and 2 ra areas (<> 180 deg) 

    Parameters
    ----------
    data : pandas df
        Data to process.
    var : str, optional
        variable for the slices. The default is 'pixDec'.
    varb : str, optional
        output variable. The default is 'Dec'.
    varsum : list(str), optional
        list of columns to consider. The default is ['nvisits','nvisits_u',
                                                     'nvisits_g','nvisits_r',
                                                     'nvisits_i','nvisits_z',
                                                     'nvisits_y','density'].
    bins : array, optional
        bins for slices. The default is np.arange(-90.,90.,10.).

    Returns
    -------
    res : pandas df
        the result.

    """
    
    
    group = data.groupby(pd.cut(data[var], bins),observed=False)
    nvisits_sum = data['nvisits'].sum()
    nvisits_med = data['nvisits'].median()
    nvisits_mean = data['nvisits'].mean()
    
    idx = data['pixDec'] <= 10
    nvisits_min = data[idx]['nvisits'].min()
    
    ref_med = {}
    ref_mean = {}
    for vv in varsum:
        ref_med[vv] = data[vv].median()
        ref_mean[vv] = data[vv].mean()
    
    res = pd.DataFrame()
    ra_min = 0.
    ra_max = 360.
    nra = 3
    ra_width = 180.
    bins_ra = np.linspace(ra_min,ra_max,nra,endpoint=False)
    bins_ra = np.arange(ra_min,ra_max+ra_width,ra_width)
    
    for name,gr in group:
        
        groupb = gr.groupby(pd.cut(gr['pixRA'], bins_ra),observed=False)
        for nameb, grb in groupb:
            dd = {}
            dd['{}_min'.format(varb)] = [float(name.left)]
            dd['{}_max'.format(varb)] = [float(name.right)]
            dd['RA_min'] = [float(nameb.left)]
            dd['RA_max'] = [float(nameb.right)]
            for vv in varsum:
                dd[vv] = [int(grb[vv].sum())]
                #dd[vv] = [grb[vv].mean()]
                dd['{}_std'.format(vv)] = [grb[vv].std()]
                dd['diff_{}'.format(vv)] = [grb[vv].mean()/ref_mean[vv]]
                """
                dd['frac_{}'.format(vv)] = [100.*gr[vv].sum()/nvisits_sum]
                dd['diff_{}'.format(vv)] = [gr[vv].median()-nvisits_med]
                dd['doff_{}'.format(vv)] = [gr[vv].mean()-nvisits_mean]
                #dd['daff_{}'.format(vv)] = [gr[vv].sum()-nvisits_min]
                """
            rr = pd.DataFrame.from_dict(dd)
            
            res = pd.concat((res,rr))
    
    return res

def slices_analysis(df,plots,config,varsum):
    """
    analyze the slices and plot the result.

    Parameters
    ----------
    df : pandas df
        Data to process.
    plots : str
        var to plot.
    config : str
        config file (csv).
    varsum : str
        variable.

    Returns
    -------
    None.

    """
    
    dec_min=-80
    dec_max = 30.
    delta_dec = 2.
    bins = np.arange(dec_min,dec_max+delta_dec,delta_dec)
    
    cols = ['dbName','year']
    res = df.groupby(cols).apply(lambda x: slices_ra(x,varsum=varsum,bins=bins),
                                              include_groups=False).reset_index()
    if 'slices_db' in plots:
        for opo in [0.,180.]:
            idxc = res['RA_min']==opo
            add_figtit = '$RA \leq 180$ deg'
            if opo > 0.:
                add_figtit = '$RA \geq 180$ deg' 
           
            plot_slices_db(res[idxc],yvar='diff_density',
                           #yleg='$\Delta N_{visits}$',
                           yleg='$\Delta N_{visits}^{density}$',
                           add_figtit=add_figtit)
    
    #analyze the slices
    resb = pd.DataFrame()
    for opo in [0.,180.]:
        idxc = res['RA_min']==opo
        resc = res[idxc].groupby(cols).apply(lambda x: dec_extension(x,
                                              thresh=1.2,
                                              varx='diff_density'),
                                              include_groups=False).reset_index()
        resc['ra_slice'] = opo
        
        resb = pd.concat((resb,resc))
    
    conf = pd.read_csv(config,comment='#')
    
    ra_slice = resb['ra_slice'].unique()
    
    if 'slices_summary' in plots:
        for ra in ra_slice:
            idd = resb['ra_slice'] == ra 
            add_figtit = '$RA \leq 180$ deg'
            if ra > 0.:
                add_figtit = '$RA \geq 180$ deg'
            plot_summary_slices(resb[idd],conf,add_figtit=add_figtit)
        
    #summary -  grab year types (uniform, 1/2 rolling, rolling)
    resc = resb.groupby(cols).apply(lambda x: year_type(x),
                                    include_groups=False).reset_index()
    
    resfi = resc.groupby(['dbName']).apply(lambda x:ana_years(x),
                                           include_groups=False).reset_index()

    from sn_tools.sn_utils import clean_level
    
    resfi = clean_level(resfi)
    
    resfi['dbName'] = resfi['dbName'].str.split('_v').str.get(0)
    resfi.to_csv('os_year_types.csv',index=False)
    
def year_type(grp,col='ra_slice'):
    """
    Define the type of observing year: uniform, half-rolling,rolling

    Parameters
    ----------
    grp : pandas df
        Data to process.
    col : str, optional
        Column to estimate the type of year. The default is 'ra_slice'.

    Returns
    -------
    res : pandas df
        processed data.

    """
    
    nstripes = grp['nstripes'].sum()
    
    year_type = 'unknown'
    
    if nstripes == 0:
        year_type = 'uniform'
    else:
        idxa = grp[col] == 0
        nstripes_a = int(grp[idxa]['nstripes'].mean())
        idxb = grp[col] == 180
        nstripes_b = int(grp[idxb]['nstripes'].mean())
        
        if nstripes_a >0 and  nstripes_b>0:
            year_type='rolling'
        else:
            year_type = 'half-rolling'
            
    res = pd.DataFrame([year_type],columns=['year_type'])
    
    return res
        
def ana_years(grp):
    """
    Analysis of the year types

    Parameters
    ----------
    grp : pandas df
        Data to process.

    Returns
    -------
    res : pandas df
        The result.

    """
    
    year_types = ['uniform','half-rolling','rolling']
    
    grp = grp.sort_values(by=['year'])
    grp['year'] = grp['year'].astype(int)
    grp['year'] = grp['year'].astype(str)
    
    tt = []
    for yt in year_types:
        idx = grp['year_type'] == yt
        sel = grp[idx]
        if len(sel) > 0:
            rr = ','.join(sel['year'].to_list())
        else:
            rr = '----'
        tt.append(rr)
        
    rb = [tt]
    
    res = pd.DataFrame(rb,columns=year_types)
    
    return res

def dec_extension(grp,thresh=20,varx='diff_nvisits'):
    """
    Function to estimate the dec stripes

    Parameters
    ----------
    grp : pandas df
        Data to process.
    thresh : float, optional
        Selection value to define the stripes. The default is 20.
    varx : str, optional
        column used for selection. The default is 'diff_nvisits'.

    Returns
    -------
    res : pandas df
        The output.

    """

    idx = grp[varx] >= thresh
    
    sel = grp[idx]
    
    nstripes = 0
    stripe_depth_max=0
    stripe_depth_min=0
    
    if len(sel) > 0:
        
        ro = []
    
        selseas = season(sel.to_records(index=False),
                         season_gap=4,mjdCol='Dec_min')
        
        selseas = pd.DataFrame.from_records(selseas)
    
        dec_extens = selseas['season'].unique()
        
        for dec in dec_extens:
            idxb = selseas['season'] == dec
            
            rr = selseas[idxb]
            
            rr = rr.sort_values(by=['Dec_min'])
            
            x_min = rr['Dec_min'].min()
            x_max = rr['Dec_min'].max()
            
            x_length = x_max-x_min
            
            if x_length> 2:
                ro.append((dec,x_length,x_min,x_max))
            
    
        df = pd.DataFrame(ro,columns=['id_stripe','stripe_depth','dec_min','dec_max'])
    
        #print('stripes',grp.name,df)
        nstripes = len(df)
        stripe_depth_max = df['stripe_depth'].max()
        stripe_depth_min = df['stripe_depth'].min()
        
    rr = [(nstripes,stripe_depth_max,stripe_depth_min)]

    res = pd.DataFrame(rr,
                       columns=['nstripes','stripe_depth_max','stripe_depth_min'])

    return res

def plot_summary_slices(df, config,xvar='year',xleg='year',
                        yvar='nstripes',
                        yleg='$N_{dec}^{stripes}$',add_figtit=''):
    """
    Plot the result of the stripe analysis

    Parameters
    ----------
    df : pandas df
        Data to draw.
    config : pandas df
        config (marker, color, line style) for the plot.
    xvar : str, optional
        x-axis variable. The default is 'year'.
    xleg : str, optional
        x-axis label. The default is 'year'.
    yvar : str, optional
        y-axis variable. The default is 'nstripes'.
    yleg : str, optional
        y-axis label. The default is '$N_{dec}^{stripes}$'.
    add_figtit : str, optional
        str to add to the figure title. The default is ''.

    Returns
    -------
    None.

    """
    
    dbNames = df['dbName'].unique()
    
    fig, ax = plt.subplots(figsize=(12,8))
    if add_figtit != '':
        fig.suptitle(add_figtit)
    
    fig.subplots_adjust(right=0.75)
    
    #idx = df['nstripes'] <=1
    """
    idx &= df['stripe_depth_max'] > 0.
    idx &= df['stripe_depth_min'] > 0.
    """
    #print(df[idx][['dbName','year']])
    
    #idxb = df['dbName'] =='three_stripes_kr_v5.3.7_10yrs'
    """
    idxb = df['dbName'] =='baseline_v5.3.7_10yrs'
    print(df[idxb][['dbName','year','nstripes',
                    'stripe_depth_max','stripe_depth_min','ra_slice']])
    """
    for dbName in dbNames:
        
        idx = df['dbName'] == dbName
        
        sel = df[idx]
        
        idxb = config['dbName'] == dbName
        selconf = config[idxb]
        
        ls = selconf['ls'].values[0]
        mm = selconf['marker'].values[0]
        color = selconf['color'].values[0]
        dbName_red = selconf['dbName_plot'].values[0]
        
        plot_xy(sel,xvar=xvar,xleg=xleg,
                yvar=yvar,yleg=yleg,
                fig=fig,ax=ax,label=dbName_red,
                color=color,marker=mm,linestyle=ls)
        
        
    ax.grid(visible=True)
    ax.set_xlabel(r'{}'.format(xleg))
    ax.set_ylabel(r'{}'.format(yleg))
    
   
    ax.legend(bbox_to_anchor=(1.0, 0.7),
              ncol=1, fontsize=12, frameon=False)
    
    
def plot_slices_db(res,xvar='Dec_min',xleg='Dec [deg]',yvar='nvisits',
                    yleg='$N_{visits}$',yerr=None,add_figtit=''):
    """
    Function to plot the slices results function

    Parameters
    ----------
    res : pandas df
        Data to plot.
    xvar : str, optional
        x-axis variable. The default is 'Dec_min'.
    xleg : str, optional
        x-axis label. The default is 'Dec [deg]'.
    yvar : str, optional
        y-axis variable. The default is 'nvisits'.
    yleg : str, optional
        y-axis label. The default is '$N_{visits}$'.
    yerr : str, optional
        y err column. The default is None.
    add_figtit: str, optional
        add str to fig tit. The default is ''

    Returns
    -------
    None.

    """
    
    dbNames = res['dbName'].unique()
    
    years = range(1, 13)
    marks = ['o', 's', 'P', 'v', '^', 'p']*2
    lsb = ['solid']*6+['dashed']*6
    clrs = ['k']*2+['r']*2+['g']*2+['b']*2+['m']*2+['orange']*2

    mm = dict(zip(years, marks))
    ll = dict(zip(years, lsb))
    ccol = dict(zip(years, clrs))
   
    #import operator as op 
    
    #ops_ref= [op.le,op.gt]
   
    for dbName in dbNames:
        idx = res['dbName'] == dbName
        
        sel = res[idx]
        
        years = sel['year'].unique()
        dbName_red = dbName.split('_v5.3.7')[0]
        fig, ax = plt.subplots(figsize=(14,8))
        figtit = dbName_red
        if add_figtit != '':
            figtit += '\n {}'.format(add_figtit)
        fig.suptitle(figtit)
        fig.subplots_adjust(right=0.85)
        
        for y in years:
            
            idxb = sel['year'] == y
            
            selb = sel[idxb]
            
            ls = ll[y]
            color = ccol[y]
            marker = mm[y]
            
            #split ra<180, ra > 180
            
            plot_xy(selb,xvar=xvar,xleg=xleg,yvar=yvar,
                    yerr=yerr,
                    yleg=yleg,fig=fig,ax=ax,
                    label='year {}'.format(y),
                    color=color,
                    marker=marker,msize=10,
                    linestyle=ls,figtit='',markevery=3)
            
        
        ax.set_xlabel(r'{}'.format(xleg))
        ax.set_ylabel(r'{}'.format(yleg))
        ax.grid(visible=True)
        ax.legend(bbox_to_anchor=(1.0, 0.7),
                  ncol=1, fontsize=15, frameon=False)
        
def get_df_diff(sel,dbNames,seasons,vv,timescale='year'):
    """
    get the difference between two OS results

    Parameters
    ----------
    sel : pandas df
        Data to process.
    dbNames : list(str)
        OS to consider.
    seasons : list(int)
        Seasons.
    vv : str
        df variable to consider.
    timescale : str. Optional.
        time scale (year/season). The default is 'year'

    Returns
    -------
    ddb : pandas df
        output df.
    dbName : str
        the resulting dbName (dbNamea-dbN?ameb).
    newvar : str
        new var name in ddb.

    """
    print('allllllllll',seasons)
    dd = {}
    sel['dbName_pl'] = sel['dbName'].str.split('_v').str.get(0)
    print(sel[['dbName',timescale]])
    for i,dbName in enumerate(dbNames):
        idxa = sel['dbName'] == dbName
        idxa &= sel[timescale] == seasons[dbName]
        dd[i] = pd.DataFrame(sel[idxa])
        print('allllooooo',i,dbName,len(dd[i]),seasons[dbName])
      
    """
    ddb = dd[0].merge(dd[1],left_on=['healpixID',timescale],
                      right_on=['healpixID',timescale])
    """
    ddb = dd[0].merge(dd[1],left_on=['healpixID'],
                      right_on=['healpixID'])
    
    newvar = 'delta_{}'.format(vv)
    ddb[newvar] = ddb['{}_x'.format(vv)]-ddb['{}_y'.format(vv)]
    dbNa = ddb['dbName_x'].unique()[0]
    dbNb = ddb['dbName_y'].unique()[0]
    dbName = '{}-{}'.format(dbNa,dbNb)
    dbNa_pl = ddb['dbName_pl_x'].unique()[0]
    dbNb_pl = ddb['dbName_pl_y'].unique()[0]
    dbName_pl = '{}-{}'.format(dbNa_pl,dbNb_pl)
    vtimx = '{}_x'.format(timescale)
    vtimy = '{}_y'.format(timescale)
    ddb[vtimx] = ddb[vtimx].astype(str)
    ddb[vtimy] = ddb[vtimy].astype(str)
    ddb[timescale] = ddb[vtimx]+'_'+ddb[vtimy]
    
    return ddb,dbName,dbName_pl,newvar

def correct_year_frac(sel):
    """
    rounding year frac

    Parameters
    ----------
    sel : pandas df
        Data to process.

    Returns
    -------
    sel : pandas df
        Output data.

    """    
    if 'year_frac' in sel.columns:
        sel['year_frac'] -= 1
        sel['year'] = sel['year'].astype(float)
        sel = sel.round({'year':1,'year_frac':1})
    
    return sel
    
def sel_years(sel):
    """
    year selection

    Parameters
    ----------
    sel : pandas df
        Data to process.

    Returns
    -------
    sel : pandas df
        Data to process.

    """
    if 'year_frac' in sel.columns:
        #tag_hotspot(sel)

        #plot_nvisits_cumsum(sel)

        #remove hot spots
        print(sel[['year_frac','year']])

        idx = sel['year_frac'] == sel['year']
        sel = sel[idx]
        
    return sel