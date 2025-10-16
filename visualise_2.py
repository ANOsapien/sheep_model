#!/usr/bin/env python3

import matplotlib.pyplot as plt
import matplotlib.animation as animation
from matplotlib.colors import hsv_to_rgb
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.animation import FFMpegWriter
import os
from datetime import datetime
from glob import glob


def read_simulation_data(filename):
    """Read simulation data from file"""
    frames = []
    current_frame = None
    L = None
    
    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                if line.startswith('# N='):
                    parts = line.split()
                    for p in parts:
                        if p.startswith('L='):
                            L = float(p.split('=')[1])
                continue
            
            if line.startswith('FRAME'):
                if current_frame is not None:
                    frames.append(current_frame)
                current_frame = {'particles': []}
            else:
                data = list(map(float, line.split()))
                current_frame['particles'].append({
                    'x': data[0],
                    'y': data[1],
                    'theta': data[2],
                    'vx': data[3],
                    'vy': data[4]
                })
        
        if current_frame is not None:
            frames.append(current_frame)
    
    return frames, L

def theta_to_color(theta):
    """Convert angle theta to RGB color using HSV"""
    h = (theta % (2 * np.pi)) / (2 * np.pi)
    s = 0.9
    v = 1.0
    return hsv_to_rgb([h, s, v])

def setup_figure(L):
    """Create figure and axis with colorbar"""
    fig, ax = plt.subplots(figsize=(11, 10))
    ax.set_xlim(0, L)
    ax.set_ylim(0, L)
    ax.set_aspect('equal')
    ax.set_xlabel('x', fontsize=11)
    ax.set_ylabel('y', fontsize=11)
    
    # Create colorbar
    norm = Normalize(vmin=0, vmax=2*np.pi)
    sm = ScalarMappable(cmap='hsv', norm=norm)
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax, label='Direction (radians)', pad=0.02)
    cbar.set_ticks([0, np.pi/2, np.pi, 3*np.pi/2, 2*np.pi])
    cbar.set_ticklabels(['0', 'π/2', 'π', '3π/2', '2π'])
    
    return fig, ax

def update_frame(frame_data, ax, L, arrow_scale=0.25):
    """Update plot for a frame"""
    ax.clear()
    ax.set_xlim(0, L)
    ax.set_ylim(0, L)
    ax.set_aspect('equal')
    ax.set_xlabel('x', fontsize=11)
    ax.set_ylabel('y', fontsize=11)
    ax.set_title(f'Frame {frame_data["frame_num"]}', fontsize=12, fontweight='bold')
    
    particles = frame_data['particles']
    
    # Plot all particles and arrows
    for p in particles:
        color = theta_to_color(p['theta'])
        
        # Plot particle as filled circle (no edge for smoothness)
        ax.plot(p['x'], p['y'], 'o', color=color, markersize=6.5, markeredgewidth=0)
        
        # Draw direction arrow with matching color
        ax.arrow(p['x'], p['y'], 
                arrow_len := arrow_scale * np.cos(p['theta']), 
                arrow_scale * np.sin(p['theta']),
                head_width=0.12, head_length=0.1, 
                fc=color, ec=color, alpha=0.8, linewidth=1.2)

def animate_simulation(filename, L):
    """Create animation from simulation data"""
    frames, L_from_file = read_simulation_data(filename)
    
    if L is None:
        L = L_from_file
    
    if not frames:
        print("No frames found in data file!")
        return
    
    print(f"Loaded {len(frames)} frames, L={L}")
    
    fig, ax = setup_figure(L)
    
    # Add frame information to each frame
    for i, frame in enumerate(frames):
        frame['frame_num'] = i
    
    def update_anim(frame_idx):
        update_frame(frames[frame_idx], ax, L, arrow_scale=0.22)
        return ax,
    
    # Smoother animation: faster frame rate, shorter interval
    anim = animation.FuncAnimation(fig, update_anim, frames=len(frames),
                                  interval=10, repeat=True, blit=False)
    
    plt.tight_layout()
    plt.show()


def get_latest_simulation_file(base_dir="simulations"):
    """Find the most recent simulation_data.txt in all subfolders"""
    candidates = glob(os.path.join(base_dir, "*/simulation_data.txt"))
    if not candidates:
        raise FileNotFoundError(f"No simulation_data.txt found under {base_dir}/")
    # sort by modification time
    latest = max(candidates, key=os.path.getmtime)
    return latest


if __name__ == '__main__':
    # Automatically get the most recent simulation file
    filename = get_latest_simulation_file()
    print(f"🔍 Found latest simulation: {filename}")
    
    # ANIMATION SPEED CONTROL
    ANIMATION_INTERVAL_MS = 0.5  # milliseconds between frames

    # Read simulation data
    frames, L = read_simulation_data(filename)

    # --- Parse parameters from header ---
    N = rho = eta = None
    with open(filename, 'r') as f:
        for line in f:
            if line.startswith('#'):
                parts = line.replace(',', '').split()
                for p in parts:
                    if p.startswith('N='):
                        N = p.split('=')[1]
                    elif p.startswith('rho='):
                        rho = p.split('=')[1]
                    elif p.startswith('eta='):
                        eta = p.split('=')[1]
                    elif p.startswith('L='):
                        try:
                            L = float(p.split('=')[1])
                        except ValueError:
                            pass

    if not frames:
        print("No frames found in data file!")
        exit(1)

    print(f"Loaded {len(frames)} frames, L={L}")
    print(f"Total duration: {len(frames) * ANIMATION_INTERVAL_MS / 1000:.1f} seconds")

    # --- Create timestamped output folder ---
    timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")
    folder_name = f"outputs/{timestamp}"
    if N or rho or eta:
        folder_name += f"_N{N or ''}_rho{rho or ''}_eta{eta or ''}"
    os.makedirs(folder_name, exist_ok=True)

    # Define file paths
    output_video = os.path.join(folder_name, "simulation_fast.mp4")
    metadata_file = os.path.join(folder_name, "metadata.txt")

    # --- Save metadata ---
    with open(metadata_file, 'w') as meta:
        meta.write("Simulation Metadata\n")
        meta.write("===================\n")
        meta.write(f"Date & Time : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        if N: meta.write(f"N           : {N}\n")
        if rho: meta.write(f"rho         : {rho}\n")
        if eta: meta.write(f"eta         : {eta}\n")
        if L: meta.write(f"L           : {L}\n")
        meta.write(f"Frames      : {len(frames)}\n")
        meta.write(f"Interval(ms): {ANIMATION_INTERVAL_MS}\n")
        meta.write(f"FPS         : 30\n")
    print(f"📝 Saved metadata to {metadata_file}")

    # --- Setup figure ---
    fig, ax = setup_figure(L)
    
    for i, frame in enumerate(frames):
        frame['frame_num'] = i

    def update_anim(frame_idx):
        update_frame(frames[frame_idx], ax, L, arrow_scale=0.22)
        return ax,

    # --- Create and save animation ---
    anim = animation.FuncAnimation(fig, update_anim, frames=len(frames),
                                  interval=ANIMATION_INTERVAL_MS, repeat=True, blit=False)

    writer = FFMpegWriter(fps=30)
    print(f"🎬 Saving animation to {output_video} ...")
    anim.save(output_video, writer=writer)
    print(f"✅ Saved high-speed video to {output_video}")

    plt.tight_layout()
    plt.show()
