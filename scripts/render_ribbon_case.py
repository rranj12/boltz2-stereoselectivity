"""Publication ribbon views of the existing PORCN case; changes display only.

Run with /Applications/PyMOL.app/Contents/bin/python scripts/render_ribbon_case.py
"""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import pymol
from pymol import cmd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'results/structural_case'
OUT = DATA / 'ribbon'
OUT.mkdir(exist_ok=True)
pymol.finish_launching(['pymol', '-cq'])
cmd.reinitialize()
cmd.bg_color('white')
for setting, value in [('orthoscopic',1), ('antialias',2), ('ray_shadows',0),
                       ('ray_opaque_background',1), ('depth_cue',0), ('specular',0.12),
                       ('ambient',0.45), ('direct',0.65), ('cartoon_fancy_helices',1),
                       ('cartoon_smooth_loops',1), ('cartoon_flat_sheets',1),
                       ('cartoon_transparency',0), ('cartoon_loop_radius',0.17),
                       ('cartoon_oval_width',0.16), ('cartoon_oval_length',0.85),
                       ('cartoon_sampling',14), ('stick_quality',24), ('sphere_quality',3)]:
    cmd.set(setting, value)
cmd.set('label_color','black')
cmd.set('label_outline_color','white')
cmd.set('label_size',28)
cmd.set('label_position',[0,-4,0])
cmd.set('float_labels',1)
cmd.set_color('ribbon_slate',[0.60,0.70,0.77])
cmd.set_color('request_s',[0.0,0.45,0.62])
cmd.set_color('request_r',[0.80,0.25,0.48])
cmd.set_color('checkpoint2_gold',[0.88,0.56,0.08])
for arm in ('a','b'):
    for stage in ('cp2','cp3'):
        key=f'{arm}_r0_{stage}'
        cmd.load(str(DATA/'poses'/f'{key}_protein.pdb'),key+'_protein')
        cmd.load(str(DATA/'poses'/f'{key}_ligand.mol'),key+'_ligand')
        cmd.dss(key+'_protein')
        cmd.color('ribbon_slate',key+'_protein')
        cmd.set('stick_radius',0.20,key+'_ligand')
cmd.hide('everything','all')
cmd.disable('all')


def reset():
    cmd.hide('everything','all')
    cmd.disable('all')


def protein(obj, selection=None):
    cmd.enable(obj)
    cmd.show('cartoon',selection or obj)
    cmd.set('cartoon_transparency',0.85 if obj != 'PORCN_full' else 0.55,obj)


def ligand(obj, color):
    cmd.enable(obj)
    cmd.show('sticks',obj)
    cmd.color(color,obj)
    cmd.show('spheres',obj)
    cmd.set('sphere_scale',0.18,obj)
    cmd.set('sphere_scale',0.36,obj+' and index 2')
    cmd.set('stick_transparency',0,obj)


def save_scene(name):
    cmd.deselect()
    cmd.scene(name,'store')
    cmd.png(str(OUT/f'{name}.png'),1600,900,dpi=450,ray=1)

# Whole predicted protein; full-length structural context comes from CP2 only.
cmd.create('PORCN_full','a_r0_cp2_protein')
cmd.create('overview_ligand','a_r0_cp2_ligand')
protein('PORCN_full')
ligand('overview_ligand','checkpoint2_gold')
cmd.set('stick_radius',0.38,'overview_ligand')
cmd.orient('a_r0_cp2_protein')
cmd.turn('x',-15)
cmd.turn('y',25)
cmd.zoom('PORCN_full',-5.0)
cmd.clip('slab',150)
save_scene('01_PORCN_ribbon')

# Common camera and protein residue subset in the three pocket panels.
# Hide distant ribbons to avoid opaque foreground occlusion; no coordinates move.
cmd.orient('a_r0_cp2_ligand or a_r0_cp3_ligand')
cmd.turn('x',25)
cmd.turn('y',-10)
cmd.zoom('a_r0_cp2_ligand or a_r0_cp3_ligand',5.0)
pocket_view=cmd.get_view()
for stage in ('cp2','cp3'):
    reset()
    p=f'a_r0_{stage}_protein'
    selection=f'byres ({p} within 10 of (a_r0_cp2_ligand or a_r0_cp3_ligand))'
    protein(p, selection)
    a=f'a_r0_{stage}_ligand'; b=f'b_r0_{stage}_ligand'
    ligand(a,'request_s'); ligand(b,'request_r')
    cmd.set('stick_radius',0.34,a)
    cmd.set('stick_radius',0.18,b)
    cmd.set('stick_transparency',0.25,a)
    cmd.set('sphere_transparency',0.25,a)
    cmd.hide('spheres',b)
    cip='S' if stage=='cp2' else 'R'
    cmd.label(a+' and index 2',repr('C48: '+cip))
    cmd.set_view(pocket_view)
    save_scene('02_CP2_pocket' if stage=='cp2' else '03_CP3_pocket')

# Separate objects keep the stage colours/thickness independent of other scenes.
reset()
cmd.create('CP2_S_pose','a_r0_cp2_ligand')
cmd.create('CP3_R_pose','a_r0_cp3_ligand')
for obj,color in [('CP2_S_pose','checkpoint2_gold'),('CP3_R_pose','request_s')]:
    ligand(obj,color)
    cmd.set('sphere_transparency',0,obj)
    cmd.label(obj+' and index 2',repr('C48: S' if obj=='CP2_S_pose' else 'C48: R'))
    cmd.set('label_position',[1,-4,0] if obj=='CP2_S_pose' else [-3,10,0],obj+' and index 2')
    cmd.set('label_color',color,obj)
    cmd.set('stick_radius',0.30,obj)
    cmd.set('stick_transparency',0,obj)
protein('a_r0_cp3_protein','byres (a_r0_cp3_protein within 10 of (CP2_S_pose or CP3_R_pose))')
cmd.set_view(pocket_view)
save_scene('04_stage_comparison')
cmd.scene('04_stage_comparison','recall')
cmd.set('scene_buttons',1)
cmd.save(str(OUT/'PORCN_ribbon.pse'))

# Single, consistent typographic grid; high-resolution lossless masters.
font='/System/Library/Fonts/Helvetica.ttc'
def ft(size): return ImageFont.truetype(font,size)
canvas=Image.new('RGB',(3200,2320),'white')
draw=ImageDraw.Draw(canvas)
panels=[('A','PORCN: whole-protein ribbon','01_PORCN_ribbon',
         'Checkpoint 2 · CHEMBL3633801','Full predicted protein; ligand in gold'),
        ('B','Checkpoint 2: exported structure','02_CP2_pocket',
         'Both inputs yield S · ligand RMSD 0.014 Å',None),
        ('C','Checkpoint 3: scored structure','03_CP3_pocket',
         'Both inputs yield R · ligand RMSD 0.010 Å',None),
        ('D','Checkpoint 2 vs Checkpoint 3','04_stage_comparison',
         'CHEMBL3633801: S to R · ligand RMSD 9.27 Å',None)]
for i,(letter,title,stem,line1,line2) in enumerate(panels):
    x=(i%2)*1600; y=(i//2)*1160
    draw.text((x+48,y+18),letter,font=ft(62),fill='#152a38')
    draw.text((x+128,y+29),title,font=ft(46),fill='#152a38')
    canvas.paste(Image.open(OUT/f'{stem}.png').convert('RGB'),(x,y+105))
    draw.text((x+48,y+1012),line1,font=ft(43),fill='#263f4e')
    if line2:
        draw.text((x+48,y+1077),line2,font=ft(42),fill='#536572')
    else:
        items=[('#00739e','3801: S request'),('#cc407a','3803: R request')] if i in (1,2) else [('#e08f14','Checkpoint 2 (S)'),('#00739e','Checkpoint 3 (R)')]
        for j,(color,label) in enumerate(items):
            xx=x+48+j*700
            draw.rounded_rectangle((xx,y+1091,xx+65,y+1105),radius=7,fill=color)
            draw.text((xx+88,y+1077),label,font=ft(42),fill='#536572')
# Coordinate-derived stereo diagrams distinguish identity inversion from pose motion.
canvas.save(OUT/'PORCN_ribbon_views.png',dpi=(450,450))
stereo=Image.new('RGB',(3200,1000),'white')
sd=ImageDraw.Draw(stereo)
sd.text((48,12),'E',font=ft(62),fill='#152a38')
sd.text((128,23),'Chirality assigned from captured 3D coordinates',font=ft(46),fill='#152a38')
for i,(cip,title,color) in enumerate([('S','Checkpoint 2: S','#bf7800'),('R','Checkpoint 3: R','#00739e')]):
    x=i*1600
    sd.text((x+48,110),title,font=ft(48),fill=color)
    stereo.paste(Image.open(OUT/f'chirality_{cip}.png').convert('RGB'),(x+40,175))
sd.line((1515,560,1680,560),fill='#344c5b',width=7)
sd.polygon([(1680,560),(1650,544),(1650,576)],fill='#344c5b')
sd.text((48,940),'CHEMBL3633801 · same 2D layout; wedge direction changes at C48',font=ft(42),fill='#536572')
stereo.save(OUT/'chirality_flip.png',dpi=(450,450))
combined=Image.new('RGB',(3200,3320),'white')
combined.paste(canvas,(0,0)); combined.paste(stereo,(0,2320))
canvas=combined
canvas.save(OUT/'PORCN_ribbon_figure.png',dpi=(450,450))
canvas.save(OUT/'PORCN_ribbon_figure.tiff',compression='tiff_lzw',dpi=(450,450))
canvas.save(OUT/'PORCN_ribbon_figure.pdf',resolution=450)
preview=canvas.copy(); preview.thumbnail((1600,1660))
preview.save(OUT/'PORCN_ribbon_preview.png')
print('Saved four ribbon scenes, PyMOL session, 450-dpi PNG/TIFF/PDF and preview.')
cmd.quit()
