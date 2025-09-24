#!/usr/bin/env python

# From https://www.geodose.com/2018/03/create-elevation-profile-generator-python.html

'''The WGS84 oblate spheroid model of the earth is used to move in equally
spaced intervals across the earth at sea level.  For each lat/lon,
open-elevation.com is used to retrieve terrain elevation values above sea
level.

See open-elevation.com API:
https://github.com/Jorl17/open-elevation/blob/master/docs/api.md

JSON code drawn from ELEVATION PROFILE APP GENERATOR, ideagora geomatics-2018
http://geodose.com

Mike Markowski, mike.ab3ap@gmail.com
Jan 2023
''' 

from pathlib import Path
try:
    import dted
except ModuleNotFoundError:
    print('Module dted does not exist.  Only ITM area mode is available.')
import earth
import json
import matplotlib.pyplot as plt
import numpy as np
import sys
import urllib.request

dtedTiles = {} # Dictionary of DTED tiles read in.

#  DTED1## lat0, lat1, lon0, lon1
dted1cd = [
    [101, 66, 84, -180, -108],
    [102, 66, 84, -108, -66],
    [103, 66, 84, -66, -24],
    [104, 66, 84, -24, 72],
    [105, 66, 84, 72, 114],
    [106, 66, 84, 114, 180],
    [107, 54, 66, -180, -126],
    [108, 54, 66, -126, -90],
    [109, 54, 66, -90, -12],
    [110, 54, 66, -12, 36],
    [111, 54, 66, 36, 72],
    [112, 54, 66, 72, 108],
    [113, 54, 66, 108, 144],
    [114, 54, 66, 144, 180],
    [115, 42, 54, -180, -108],
    [116, 42, 54, -108, -90],
    [117, 42, 54, -90, -72],
    [118, 42, 54, -72, -12],
    [119, 42, 54, -12, 12],
    [120, 42, 54, 12, 30],
    [121, 42, 54, 30, 48],
    [122, 42, 54, 48, 66],
    [123, 42, 54, 66, 84],
    [124, 42, 54, 84, 102],
    [125, 42, 54, 102, 120],
    [126, 42, 54, 120, 138],
    [127, 42, 54, 138, 180],
    [128, 30, 42, -180, -108],
    [129, 30, 42, -108, -90],
    [130, 30, 42, -90, -12],
    [131, 30, 42, -12, 6],
    [132, 30, 42, 6, 24],
    [133, 30, 42, 24, 42],
    [134, 30, 42, 42, 60],
    [135, 30, 42, 60, 78],
    [136, 30, 42, 78, 96],
    [137, 30, 42, 96, 114],
    [138, 30, 42, 114, 132],
    [139, 30, 42, 132, 180],
    [140, 12, 30, -180, -102],
    [141, 12, 30, -102, -84],
    [142, 12, 30, -84, -18],
    [143, 12, 30, -18, -6],
    [144, 12, 30, -6, 6],
    [145, 12, 30, 6, 18],
    [146, 12, 30, 18, 30],
    [147, 12, 30, 30, 42],
    [148, 12, 30, 42, 54],
    [149, 12, 30, 54, 72],
    [150, 12, 30, 72, 84],
    [151, 12, 30, 84, 96],
    [152, 12, 30, 96, 108],
    [153, 12, 30, 108, 126],
    [154, 12, 30, 126, 180],
    [155, 0, 12, -180, -66],
    [156, 0, 12, -66, -6],
    [157, 0, 12, -6, 12],
    [158, 0, 12, 12, 30],
    [159, 0, 12, 30, 48],
    [160, 0, 12, 48, 108],
    [161, 0, 12, 108, 150],
    # [162, 0, 12, 150, 180], # No disc 162, ocean only.
    [163, -16, 0, -180, -72],
    [164, -18, 0, -72, -60],
    [165, -18, 0, -60, -48],
    [166, -18, 0, -48, 12],
    [167, -18, 0, 12, 24],
    [168, -18, 0, 24, 36],
    [169, -18, 0, 36, 108],
    [170, -18, 0, 108, 126],
    [171, -18, 0, 126, 138],
    [172, -18, 0, 138, 156],
    # [173, -18, 0, 156, 180], # No disc 173, ocean only.
    [174, -36, -18, -180, -66],
    [175, -36, -18, -66, -54],
    [176, -36, -18, -54, 6],
    [177, -36, -18, 6, 24],
    [178, -36, -18, 24, 108],
    [179, -36, -18, 108, 126],
    [180, -36, -18, 126, 138],
    [181, -36, -18, 138, 150],
    [182, -36, -18, 150, 180],
    [183, -60, -36, -180, -54],
    [184, -60, -36, -54, 180]
]

def ddToDMS(lat_dd, lon_dd):
    # Hemispheres.
    latHemi = 'N' if lat_dd >= 0 else 'S'
    lat_dd = abs(lat_dd)
    latMin, latSec = divmod(3600*lat_dd, 60)
    latDeg, latMin = divmod(latMin, 60)

    lonHemi = 'E' if lon_dd >= 0 else 'W'
    lon_dd = abs(lon_dd)
    lonMin, lonSec = divmod(3600*lon_dd, 60)
    lonDeg, lonMin = divmod(lonMin, 60)

    return [[latHemi, int(lat_dd), latMin, latSec],
        [lonHemi, int(lon_dd), lonMin, lonSec]]

def dted1File(lat_deg, lon_deg):
    global dted1cd

    # Find DTED CD number that contains this lat/lon.
    cd = ''
    for i in range(len(dted1cd)):
        if ((dted1cd[i][1] <= lat_deg <= dted1cd[i][2])
            and (dted1cd[i][3] <= lon_deg <= dted1cd[i][4])):
            cd = dted1cd[i][0]
            break
    if cd == '':
        print('No DTED1 cd found for lat/lon %.6f / %.6f' % (lat_deg, lon_deg))
        sys.exit(1)

    latHemi = 'n' if lat_deg >= 0 else 's'
    lonHemi = 'e' if lon_deg >= 0 else 'w'
    # Example dt1file: dted128/dted/w109/n30.dt1
    lonStr = '%c%03d' % (lonHemi, int(abs(np.floor(lon_deg))))
    latStr = '%c%02d' % (latHemi, int(abs(np.floor(lat_deg))))
    dt1file = ('tcd_dted%d/dted/%s/%s.dt1' % (cd, lonStr, latStr))
    return dt1file

def pfl(P1, P2, terrain, path, n=100):
    match terrain:
        case 'dted':
            return pflDted1(P1, P2, path, n)
        case 'open':
            return pflOpenEl(P1, P2, path, n)
        case _:
            print('pfl: unknown terrain type "%s".' % terrain)
            return None

def pflDted1(P1, P2, dtedPath, n=100):
    global dtedTiles

    # Use WGS84 to move along earth in constant intervals.
    azFwd_rad, _, dist_m, _,_,_ = earth.inverse(P1[0],P1[1], P2[0],P2[1])
    delta_m = dist_m/(n-1) # Distance between regularly spaced points.
    tile = None
    elev = []
    for i in range(n):
        lat_rad, lon_rad,_ = earth.direct(P1[0], P1[1], azFwd_rad, i*delta_m)
        lat_deg = np.degrees(lat_rad)
        lon_deg = np.degrees(lon_rad)
        ll = dted.LatLon(lat_deg, lon_deg)
        if tile == None or not ll in tile:
            fname = dted1File(lat_deg, lon_deg)
            if fname in dtedTiles.keys():
                tile = dtedTiles[fname]
            else:
                absPath = dtedPath + '/' + fname
                try:
                    tile = dted.Tile(absPath)
                except FileNotFoundError:
                    print('DTED file not found: %s' % absPath)
                    sys.exit(1)
                dtedTiles[fname] = tile # Cache for faster future ref.
        elev.append(tile.get_elevation(ll)) # Retrieve DTED elevation.
    elev = np.array(elev)
    rng = delta_m*np.arange(elev.size)
    return rng, np.array(elev)

def pflOpenEl(P1, P2, url, n=100):
    '''Return terrain elevation profile between lat/lon pairs (radians) P1
    and P2.  Also returned is the distance, using WGS84 earth model,
    between the regularly spaced points.

    Inputs:
      P1, P2 (lists [lat,lon]): lat/lon endpoints of profile desired.
      n (int): default 100, number of points in profile.
    Outputs:
      ([float], float): list of terrain elevations (m) above sea level, and
      distance (m) between regularly spaced points.
    '''

    # Use WGS84 to move along earth in constant intervals.
    azFwd_rad, _, dist_m, _,_,_ = earth.inverse(P1[0],P1[1], P2[0],P2[1])
    delta_m = dist_m/(n-1) # Distance between regularly spaced points.
    lats = []
    lons = []
    for i in range(n):
        lat_rad, lon_rad,_ = earth.direct(P1[0],P1[1], azFwd_rad, i*delta_m)
#       print('%d: %.6f / %.6f' % (i, np.degrees(lat_rad), np.degrees(lon_rad)))
        lats.append(lat_rad)
        lons.append(lon_rad)

    # Create dictionary of dictionaries for open-elevation.com:
    # {'locations':[{'latitude':<lat>,'longitude':<lon>}, ...]}
    lats_deg = np.degrees(lats) # open-elevation requires decimal degrees.
    lons_deg = np.degrees(lons)
    locs = n*[{}] # Make n empty lat/lon dictionaries.
    for i in range(n):
        locs[i] = {'latitude':lats_deg[i], 'longitude':lons_deg[i]}
    location = {'locations':locs}

    # Generate JSON data for web Post and send to open-elevation.com.
    jsonDict = json.dumps(location, skipkeys=int).encode('utf8')
    try:
        response = urllib.request.Request(url, jsonDict,
            headers={'Content-Type': 'application/json'}) # Send web request.
    except ValueError:
        print('Bad open-elevation url: %s' % url)
        sys.exit(1)
    try:
        fp = urllib.request.urlopen(response)
    except:
        print('No response from %s.' % url)
        print('Consider installing your own open-elevation server.')
        sys.exit(1)

    # Retrieve open-elevation reply and convert to string.
    resByte = fp.read()
    resStr = resByte.decode('utf8')
    jsStr = json.loads(resStr)
    fp.close()

    # Reply is dictionary whose only key is 'results':
    # {'results': [{'latitude':<lat>,'longitude':<lon>,'elevation':<el>}, ...]
    elev = []
    for j in range(len(jsStr['results'])):
        elev.append(jsStr['results'][j]['elevation'])
    rng = delta_m*np.arange(pfl.size)/1e3
    return rng, np.array(elev)

def cli(argv):
    el = 'dted'
    lat1_deg =  40.008635 # WA3GMS repeater, approx.
    lon1_deg = -75.927754 # WA3GMS repeater, approx.
    lat2_deg =  39.805790 # AB3AP!
    lon2_deg = -75.793040 # AB3AP!
    i = 0
    a1 = 30 # 30m antenna
    a2 = 7 # 7m antenna
    n = 10
    while i < len(argv):
        match argv[i]:
            case '-a1': # Antenna 1 structure height, meters.
                i += 1
                a1 = float(argv[i])
            case '-a2': # Antenna 1 structure height, meters.
                i += 1
                a2 = float(argv[i])
            case '-e': #
                i += 1
                el = argv[i] # 'dted' or 'open'.
            case '-lat1': #
                i += 1
                lat1_deg = float(argv[i])
            case '-lon1': #
                i += 1
                lon1_deg = float(argv[i])
            case '-lat2': #
                i += 1
                lat2_deg = float(argv[i])
            case '-lon2': #
                i += 1
                lon2_deg = float(argv[i])
            case '-n':    # Arb IP address
                i += 1
                n = int(argv[i])
            case _:
                s = 'Usage: profile [-n numPoints] [-a{1|2} height_m] '
                print(s)
                s = '               [-lat{1|2} lat_deg] [-lon{1|2} lon_deg]'
                print(s)
                sys.exit(1)
        i += 1
    return n, a1, a2, el, [lat1_deg, lon1_deg], [lat2_deg, lon2_deg]

def main(argv):

    prog = argv[0]
    n, a1, a2, el, pt1, pt2 = cli(argv[1:])

    P1 = [np.radians(pt1[0]), np.radians(pt1[1])]
    P2 = [np.radians(pt2[0]), np.radians(pt2[1])]
    if el == 'dted':
        rng, pfl = pflDted1(P1, P2, '/data/dted1', n)
    else:
        rng, pfl = pflOpenEl(P1, P2, n)
    rng /= 1e3
    if False:
        print('Dist between points (m): %.2f' % L)
        print('Elev above sea level (m):')
        print(pfl)

    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(8, 4), dpi=120)
    ax = fig.add_subplot(1, 1, 1)
    ax.set_title('Terrain Profile')
    ax.set_xlabel('Distance (km)')
    ax.set_ylabel('Elevation (m)')
    ax.grid(True)
    ax.fill_between(rng, pfl, color='navajowhite', alpha=0.5)
    ax.plot(rng, pfl, label='Elevation', color='saddlebrown', lw=0.5)
    # Add antenna heights before drawing line between stations.
    ax.plot([rng[0],rng[-1]], [a1+pfl[0],a2+pfl[-1]],
        '--', color='gray', lw=0.75)
    plt.show()

if __name__ == '__main__':
    main(sys.argv)
