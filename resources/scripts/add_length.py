#!/usr/bin/env python3
"""
Script para procesar un archivo BED y añadir la suma acumulativa 
de las longitudes a las posiciones de inicio.
"""

import sys
import argparse

def process_bed_file(input_file, output_file):
    """
    Procesa un archivo BED añadiendo la suma acumulativa de longitudes
    a las posiciones de inicio.
    
    Args:
        input_file: Ruta al archivo BED de entrada
        output_file: Ruta al archivo BED de salida
    """
    
    cumulative_length = 0
    
    try:
        with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
            for line_num, line in enumerate(infile, 1):
                line = line.strip()
                
                # Saltar líneas vacías
                if not line:
                    continue
                
                # Dividir la línea en columnas
                parts = line.split('\t')
                
                # Verificar que tengamos al menos 4 columnas
                if len(parts) < 4:
                    print(f"Advertencia: Línea {line_num} tiene menos de 4 columnas, saltando...")
                    continue
                
                try:
                    chromosome = parts[0]
                    start_pos = int(parts[1])
                    length = int(parts[2])
                    tag = parts[3]
                    
                    # Calcular la nueva posición con la suma acumulativa
                    new_start_pos = start_pos + cumulative_length
                    
                    # Escribir la línea modificada
                    outfile.write(f"{chromosome}\t{new_start_pos}\t{length}\t{tag}\n")
                    
                    # Actualizar la suma acumulativa para la siguiente línea
                    cumulative_length += length
                    
                except ValueError as e:
                    print(f"Error procesando línea {line_num}: {e}")
                    print(f"Contenido de la línea: {line}")
                    continue
                    
        print(f"Archivo procesado exitosamente.")
        print(f"Suma total de longitudes: {cumulative_length}")
        
    except FileNotFoundError:
        print(f"Error: No se pudo encontrar el archivo '{input_file}'")
        sys.exit(1)
    except IOError as e:
        print(f"Error de E/S: {e}")
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(
        description='Procesa un archivo BED añadiendo suma acumulativa de longitudes a las posiciones'
    )
    parser.add_argument(
        'input_file',
        help='Archivo BED de entrada'
    )
    parser.add_argument(
        'output_file',
        help='Archivo BED de salida'
    )
    parser.add_argument(
        '--verbose',
        action='store_true',
        help='Muestra información detallada del procesamiento'
    )
    
    args = parser.parse_args()
    
    if args.verbose:
        print(f"Procesando archivo: {args.input_file}")
        print(f"Archivo de salida: {args.output_file}")
    
    process_bed_file(args.input_file, args.output_file)
    
    if args.verbose:
        print("Proceso completado.")

if __name__ == "__main__":
    main()